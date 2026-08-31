#!/usr/bin/env python3
"""Flag *_incomplete-bin OTUs that are almost certainly the same real
molecule as an OTU already correctly captured elsewhere (a primary bin,
or another *_incomplete bin).

Why this exists: demux_incomplete.py's recovery logic can mislabel real,
correctly-amplified DNA under the wrong primer's bin name when that
primer's target motif happens to be a broadly-conserved sequence that
shows up elsewhere in real COI DNA, independent of which primer actually
produced a given read (confirmed directly on real data -- see
docs/demux_diagnostics.md). The mislabeled read is still real; the risk
isn't fabricated data, it's DOUBLE-COUNTING -- the same real detection
could be counted once under its correct bin and again under the
mislabeled one, inflating apparent richness in the liberal reporting
tier.

This only reports; it does not relabel or delete anything. Downstream
counting/taxonomy work (not yet built) can consult this report to exclude
flagged duplicates.

Duplicate criterion deliberately mirrors the -aL lesson from
workflow/rules/cluster.smk (see docs/cluster_polish_diagnostics.md):
checking coverage relative to only one sequence is exactly what let a
short, coincidental overlap look like a strong match before. A pair only
counts as the same detection if identity >= --min-identity AND the
alignment covers >= --min-coverage of BOTH sequences, not just the
shorter one.
"""
import argparse
import re
import subprocess
import sys
from pathlib import Path


def parse_fasta(path):
    seqs = {}
    cur = None
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                cur = line[1:].strip().split()[0]
                seqs[cur] = []
            else:
                seqs[cur].append(line.strip())
    return {k: "".join(v) for k, v in seqs.items()}


def cigar_spans(cigar):
    """Return (query_span, ref_span) consumed by a CIGAR string."""
    q = r = 0
    for length, op in re.findall(r"(\d+)([MIDNSHP=X])", cigar):
        length = int(length)
        if op in "M=X":
            q += length
            r += length
        elif op == "I":
            q += length
        elif op in "DN":
            r += length
    return q, r


def run_minimap2(query_fa, ref_fa, minimap2_bin, threads):
    # Stock map-ont seeding (k=15, w=10), NOT polish_clusters.py's -k8 -w1.
    # That aggressive setting is safe there because each call has exactly
    # ONE tiny target sequence (a single cluster's draft) -- here the
    # reference is a pooled index of ~145,000 sequences, and -w1 (near-zero
    # minimizer downsampling) blew the index up to 4+GB RAM and climbing
    # (confirmed directly: killed a real run at 4.2GB RSS with the system
    # already down to 804MB free). Also unnecessary: this is a >=99%-
    # identity near-exact-match search, not rescuing weak signal from noisy
    # raw reads, so default seeding sensitivity is already more than enough.
    cmd = [minimap2_bin, "-ax", "map-ont", "--secondary=no",
           "-t", str(threads), str(ref_fa), str(query_fa)]
    print("+", " ".join(str(c) for c in cmd), file=sys.stderr)
    p = subprocess.run(cmd, capture_output=True, text=True, check=True)
    return p.stdout


def find_hits(sam_text, query_lens, ref_lens, min_identity, min_coverage):
    hits = []
    for line in sam_text.splitlines():
        if line.startswith("@"):
            continue
        f = line.split("\t")
        flag = int(f[1])
        if flag & 4:  # unmapped
            continue
        qname, rname, cigar = f[0], f[2], f[5]
        de = None
        for tag in f[11:]:
            if tag.startswith("de:f:"):
                de = float(tag[5:])
        if de is None:
            continue
        identity = 1 - de
        if identity < min_identity:
            continue
        q_span, r_span = cigar_spans(cigar)
        q_len = query_lens.get(qname)
        r_len = ref_lens.get(rname)
        if not q_len or not r_len:
            continue
        q_cov = q_span / q_len
        r_cov = r_span / r_len
        if q_cov >= min_coverage and r_cov >= min_coverage:
            hits.append((qname, rname, identity, q_cov, r_cov))
    return hits


def write_ref_fasta(path, bins):
    """bins: {bin_name: {seq_id: seq}}. Returns {global_id: length}."""
    lens = {}
    with open(path, "w") as f:
        for bin_name, seqs in bins.items():
            for sid, seq in seqs.items():
                gid = f"{bin_name}::{sid}"
                f.write(f">{gid}\n{seq}\n")
                lens[gid] = len(seq)
    return lens


def write_query_fasta(path, seqs):
    lens = {}
    with open(path, "w") as f:
        for sid, seq in seqs.items():
            f.write(f">{sid}\n{seq}\n")
            lens[sid] = len(seq)
    return lens


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--barcode", required=True)
    ap.add_argument("--primary-otus", nargs="+", required=True,
                     help="amplicon_name:fasta_path pairs for the primary bins")
    ap.add_argument("--incomplete-otus", nargs="+", required=True,
                     help="amplicon_name:fasta_path pairs for the *_incomplete bins")
    ap.add_argument("--min-identity", type=float, default=0.99)
    ap.add_argument("--min-coverage", type=float, default=0.80)
    ap.add_argument("--minimap2", default="minimap2")
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--tmpdir", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    tmpdir = Path(args.tmpdir)
    tmpdir.mkdir(parents=True, exist_ok=True)

    def load_bins(pairs):
        bins = {}
        for pair in pairs:
            name, path = pair.split(":", 1)
            bins[name] = parse_fasta(path)
        return bins

    primary_bins = load_bins(args.primary_otus)
    incomplete_bins = load_bins(args.incomplete_otus)

    results = []  # (query_bin, query_id, match_bin, match_id, identity, q_cov, r_cov)

    # 1. each *_incomplete bin's OTUs against the pooled primary-bin OTUs
    primary_ref_fa = tmpdir / "primary_ref.fasta"
    primary_ref_lens = write_ref_fasta(primary_ref_fa, primary_bins)

    for bin_name, seqs in incomplete_bins.items():
        if not seqs:
            continue
        query_fa = tmpdir / f"{bin_name}_vs_primary.fasta"
        query_lens = write_query_fasta(query_fa, seqs)
        sam_text = run_minimap2(query_fa, primary_ref_fa, args.minimap2, args.threads)
        for qname, rname, identity, q_cov, r_cov in find_hits(
                sam_text, query_lens, primary_ref_lens, args.min_identity, args.min_coverage):
            match_bin, match_id = rname.split("::", 1)
            results.append((bin_name, qname, match_bin, match_id, identity, q_cov, r_cov))

    # 2. each pair of distinct *_incomplete bins against each other (once
    # per pair) -- catches the same real molecule swept into two different
    # incomplete bins, not just into one incomplete bin and its true
    # primary bin.
    names = list(incomplete_bins.keys())
    for i, bin_a in enumerate(names):
        for bin_b in names[i + 1:]:
            seqs_a, seqs_b = incomplete_bins[bin_a], incomplete_bins[bin_b]
            if not seqs_a or not seqs_b:
                continue
            ref_fa = tmpdir / f"{bin_b}_as_ref_for_{bin_a}.fasta"
            ref_lens = write_ref_fasta(ref_fa, {bin_b: seqs_b})
            query_fa = tmpdir / f"{bin_a}_vs_{bin_b}.fasta"
            query_lens = write_query_fasta(query_fa, seqs_a)
            sam_text = run_minimap2(query_fa, ref_fa, args.minimap2, args.threads)
            for qname, rname, identity, q_cov, r_cov in find_hits(
                    sam_text, query_lens, ref_lens, args.min_identity, args.min_coverage):
                match_bin, match_id = rname.split("::", 1)
                results.append((bin_a, qname, match_bin, match_id, identity, q_cov, r_cov))

    with open(args.out, "w") as f:
        f.write("query_bin\tquery_otu\tmatch_bin\tmatch_otu\tidentity\tquery_coverage\tmatch_coverage\n")
        for row in results:
            f.write(f"{row[0]}\t{row[1]}\t{row[2]}\t{row[3]}\t{row[4]:.4f}\t{row[5]:.4f}\t{row[6]:.4f}\n")

    print(f"{len(results)} cross-bin duplicate candidates written to {args.out}", file=sys.stderr)


if __name__ == "__main__":
    main()
