#!/usr/bin/env python3
"""Downsample one known taxon's raw reads within an amplicon bin, to simulate
low-template-depth detection scenarios for mock-community calibration.

Built to answer: "at what read depth does a given primer pair's detection of
a given species become unreliable?" -- a question a mock community can only
answer directly if it was deliberately constructed as a dilution series.
Simulating depth in silico from a SINGLE full-depth run is cheap and
standard practice, but tests a narrower thing than it might look like:
it recreates what happens with fewer SEQUENCED READS for a taxon, not
fewer TEMPLATE MOLECULES going into PCR. PCR-stage stochasticity (dropout,
early-cycle errors getting exponentially overrepresented, elevated chimera
formation when a rare template co-amplifies with an abundant one) is NOT
reproduced by downsampling reads that already came from a normal-input PCR
product. Use this to calibrate the bioinformatics pipeline's behavior at
low read depth (clustering, min_cluster_size, chimera survival) -- not as
a substitute for a real wet-lab dilution series if one exists.

Traces a target taxon's final OTU(s) back to their raw supporting reads
through BOTH clustering stages (recluster .clstr -> moderate-stage
clustered.fasta.clstr -> raw read IDs in the gated fastq), the same
traceback chain workflow/scripts/decontam.py uses for read-support
counting, extended here to recover actual read IDs, not just counts.
Every read belonging to any OTHER taxon is left untouched -- only the
target taxon's own reads are downsampled.
"""
import argparse
import csv
import gzip
import random
import re
import sys
from pathlib import Path


def parse_clstr_by_index(path):
    """cd-hit .clstr -> {cluster_index: [member_id, ...]} (ALL members, not
    just the representative -- unlike decontam.parse_clstr, which keys by
    representative and is for read-support counting, this needs the full
    membership of each cluster to recover every raw read behind it."""
    clusters = {}
    idx = None
    members = []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">Cluster"):
                if idx is not None:
                    clusters[idx] = members
                idx = int(line.split()[-1])
                members = []
            elif line.strip():
                m = re.search(r">(\S+?)\.\.\.", line)
                if m:
                    members.append(m.group(1))
        if idx is not None:
            clusters[idx] = members
    return clusters


def parse_clstr_by_representative(path):
    """cd-hit .clstr -> {representative_id: cluster_index}. Used to find
    which moderate-stage cluster a given consensus id (e.g. 'cluster_453')
    came from -- the representative's own id IS that consensus id."""
    out = {}
    idx = None
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">Cluster"):
                idx = int(line.split()[-1])
            elif line.strip().endswith("*"):
                m = re.search(r">(\S+?)\.\.\.", line)
                if m:
                    out[m.group(1)] = idx
    return out


def read_fastq(path):
    """read_id -> (header, seq, qual). Assumes 4-line-per-record, no wrapping
    (true for demux_gated/*.fastq.gz, cutadapt's own output convention)."""
    opener = gzip.open if str(path).endswith(".gz") else open
    records = {}
    with opener(path, "rt") as fh:
        while True:
            header = fh.readline()
            if not header:
                break
            seq = fh.readline()
            plus = fh.readline()
            qual = fh.readline()
            read_id = header[1:].split()[0]
            records[read_id] = (header, seq, plus, qual)
    return records


def otus_for_taxon(taxonomy_tsv, taxon):
    otus = []
    with open(taxonomy_tsv) as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            name = row.get("resolved_taxon") or row.get("taxon")
            if name == taxon:
                otus.append(row["otu"])
    return otus


def raw_reads_for_otus(otus, recluster_clstr_path, moderate_clstr_path):
    recluster_by_rep = parse_clstr_by_representative(recluster_clstr_path)
    recluster_by_idx = parse_clstr_by_index(recluster_clstr_path)
    moderate_by_idx = parse_clstr_by_index(moderate_clstr_path)

    raw_reads = set()
    missing_otus = []
    for otu in otus:
        idx = recluster_by_rep.get(otu)
        if idx is None:
            missing_otus.append(otu)
            continue
        for moderate_cluster_name in recluster_by_idx[idx]:
            # moderate_cluster_name is like "cluster_453" -- the index is the
            # trailing integer, matching polish_clusters.py's own naming of
            # cd-hit cluster N as "cluster_N".
            m_idx = int(moderate_cluster_name.rsplit("_", 1)[-1])
            raw_reads.update(moderate_by_idx.get(m_idx, []))
    if missing_otus:
        print(f"WARNING: {len(missing_otus)} OTU(s) not found in {recluster_clstr_path}: "
              f"{missing_otus}", file=sys.stderr)
    return raw_reads


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--taxonomy-tsv", required=True,
                     help="lca_assign or gbif_plausibility output for this bin")
    ap.add_argument("--taxon", required=True,
                     help="exact resolved_taxon (or taxon, if gbif wasn't run) to downsample")
    ap.add_argument("--recluster-clstr", required=True,
                     help="results/otus/{barcode}/{amplicon}.fasta.clstr")
    ap.add_argument("--moderate-clstr", required=True,
                     help="results/clusters/{barcode}/{amplicon}/clustered.fasta.clstr")
    ap.add_argument("--gated-fastq", required=True,
                     help="results/demux_gated/{barcode}/{amplicon}.fastq.gz -- the full-depth input")
    ap.add_argument("--depths", required=True,
                     help="comma-separated target read counts for the target taxon, e.g. 1000,100,10")
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--outdir", required=True,
                     help="one {depth}.fastq.gz written per requested depth")
    args = ap.parse_args()

    otus = otus_for_taxon(args.taxonomy_tsv, args.taxon)
    if not otus:
        sys.exit(f"No OTUs assigned to taxon {args.taxon!r} in {args.taxonomy_tsv}")

    target_reads = raw_reads_for_otus(otus, args.recluster_clstr, args.moderate_clstr)
    if not target_reads:
        sys.exit(f"Found {len(otus)} OTU(s) for {args.taxon!r} but traced zero raw reads -- "
                  f"check the .clstr files match this bin's actual data")

    all_records = read_fastq(args.gated_fastq)
    target_in_fastq = target_reads & all_records.keys()
    if len(target_in_fastq) != len(target_reads):
        print(f"WARNING: {len(target_reads) - len(target_in_fastq)} traced read(s) for "
              f"{args.taxon!r} not found in {args.gated_fastq} -- using only the "
              f"{len(target_in_fastq)} that are", file=sys.stderr)

    other_records = {rid: rec for rid, rec in all_records.items() if rid not in target_in_fastq}
    print(f"{args.taxon!r}: {len(target_in_fastq)} real reads across {len(otus)} OTU(s), "
          f"out of {len(all_records)} total reads in this bin", file=sys.stderr)

    rng = random.Random(args.seed)
    target_list = sorted(target_in_fastq)  # sort first -- deterministic across runs/platforms
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    for depth_str in args.depths.split(","):
        depth = int(depth_str)
        if depth > len(target_list):
            print(f"WARNING: requested depth {depth} > {len(target_list)} real reads "
                  f"available for {args.taxon!r} -- writing all {len(target_list)}, "
                  f"not a true downsample at this depth", file=sys.stderr)
            chosen = target_list
        else:
            chosen = rng.sample(target_list, depth)

        out_path = outdir / f"{depth}.fastq.gz"
        with gzip.open(out_path, "wt") as out:
            for rid, (header, seq, plus, qual) in other_records.items():
                out.write(header)
                out.write(seq)
                out.write(plus)
                out.write(qual)
            for rid in chosen:
                header, seq, plus, qual = all_records[rid]
                out.write(header)
                out.write(seq)
                out.write(plus)
                out.write(qual)
        print(f"  depth={depth}: wrote {len(other_records) + len(chosen)} reads "
              f"({len(chosen)} of {args.taxon!r}, {len(other_records)} everything else) "
              f"-> {out_path}", file=sys.stderr)


if __name__ == "__main__":
    main()
