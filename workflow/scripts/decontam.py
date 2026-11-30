#!/usr/bin/env python3
"""Decontamination against a negative-control barcode.

Two modes, run as two separate Snakemake rules sharing this script:

--mode floor:  run ONCE per amplicon, on the negative-control barcode's own
    OTUs. A negative control should have essentially nothing real in it, so
    whatever DOES show up (index hopping / barcode crosstalk / low-level
    contamination -- see Dai et al. on native/ligation barcoding crosstalk,
    relevant to the SQK-NBD114-96 native barcoding kit) sets a real, measured noise floor for
    that amplicon, rather than picking config["clustering"]["min_cluster_size"]
    out of the air. Also records which taxa (if a taxonomy TSV is given)
    appeared in the negative control at all, for the identity-based check.

--mode filter: run per real-sample barcode/amplicon. Flags (never silently
    drops) each OTU as:
    - below_noise_floor: total read support <= the negative control's own
      max for this amplicon -- as plausibly crosstalk/noise as anything the
      negative control itself produced.
    - matches_negative_control_taxon: resolved taxon (post-LCA, post-GBIF
      synonym resolution if available) also appeared in the negative
      control -- flagged regardless of this OTU's own read count, since a
      real detection and a crosstalk artifact of the same species look
      identical by count alone.
    - pass: neither flag applies.

Read support is SUMMED across every consensus that `recluster` (cd-hit-est,
config.clustering.recluster_identity) merged into a given final OTU, read
from the .clstr file -- not just the representative's own size=N -- so a
species detected via several near-identical polished consensuses gets full
credit, not just its representative's count. Depends on chimera_filter's
header-restore fix (workflow/scripts/restore_chimera_headers.py) -- without
it, size=N doesn't survive past chimera filtering at all.
"""
import argparse
import csv
import json
import re
import sys


def parse_clstr(path):
    """cd-hit .clstr -> {representative_id: [member_id, ...]}."""
    clusters = {}
    cur_members = []

    def flush():
        if not cur_members:
            return
        rep = next((m for m, is_rep in cur_members if is_rep), cur_members[0][0])
        clusters[rep] = [m for m, _ in cur_members]

    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">Cluster"):
                flush()
                cur_members = []
            elif line.strip():
                m = re.search(r">(\S+?)\.\.\.\s*(\*)?", line)
                if m:
                    cur_members.append((m.group(1), m.group(2) == "*"))
        flush()
    return clusters


def parse_sizes(consensus_clean_path):
    """consensus_clean headers -> {id: size}. Requires the chimera header-restore fix."""
    sizes = {}
    with open(consensus_clean_path) as fh:
        for line in fh:
            if line.startswith(">"):
                header = line[1:].strip()
                seq_id = header.split()[0]
                m = re.search(r"size=(\d+)", header)
                if m is None:
                    raise ValueError(
                        f"no size=N in header for {seq_id!r} in {consensus_clean_path} -- "
                        "is this file from before the chimera_filter header-restore fix? "
                        "(see workflow/scripts/restore_chimera_headers.py)"
                    )
                sizes[seq_id] = int(m.group(1))
    return sizes


def total_read_support(clstr, sizes):
    return {otu: sum(sizes.get(m, 0) for m in members) for otu, members in clstr.items()}


def load_taxonomy(path):
    """otu -> resolved taxon name, from lca_assign/gbif_plausibility output."""
    if not path:
        return {}
    taxa = {}
    with open(path) as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            name = row.get("resolved_taxon") or row.get("taxon")
            if name:
                taxa[row["otu"]] = name
    return taxa


def mode_floor(args):
    clstr = parse_clstr(args.clstr)
    sizes = parse_sizes(args.consensus_clean)
    support = total_read_support(clstr, sizes)
    taxa = load_taxonomy(args.taxonomy)

    result = {
        "amplicon": args.amplicon,
        "negative_control_barcode": args.negative_control_barcode,
        "n_otus": len(support),
        "max_read_support": max(support.values()) if support else 0,
        "read_support_by_otu": support,
        "taxa_observed": sorted(set(taxa.get(otu, "") for otu in support if taxa.get(otu))),
    }
    with open(args.out, "w") as f:
        json.dump(result, f, indent=2)
    print(f"[floor] {args.amplicon}: {result['n_otus']} negative-control OTUs, "
          f"max_read_support={result['max_read_support']}, "
          f"{len(result['taxa_observed'])} distinct taxa -> {args.out}", file=sys.stderr)


def mode_filter(args):
    clstr = parse_clstr(args.clstr)
    sizes = parse_sizes(args.consensus_clean)
    support = total_read_support(clstr, sizes)
    taxa = load_taxonomy(args.taxonomy)

    floor = json.load(open(args.floor))
    noise_floor = floor["max_read_support"]
    nc_taxa = set(floor["taxa_observed"])

    rows = []
    n_flagged = 0
    for otu, count in support.items():
        taxon = taxa.get(otu, "")
        flags = []
        if count <= noise_floor:
            flags.append("below_noise_floor")
        if taxon and taxon in nc_taxa:
            flags.append("matches_negative_control_taxon")
        status = ",".join(flags) if flags else "pass"
        if flags:
            n_flagged += 1
        rows.append({"otu": otu, "total_read_support": count, "taxon": taxon,
                      "decontam_status": status})

    with open(args.out, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=["otu", "total_read_support", "taxon",
                                                "decontam_status"], delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    print(f"[filter] {len(rows)} OTUs, {n_flagged} flagged (noise_floor={noise_floor}) -> "
          f"{args.out}", file=sys.stderr)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=["floor", "filter"], required=True)
    ap.add_argument("--clstr", required=True)
    ap.add_argument("--consensus-clean", required=True)
    ap.add_argument("--taxonomy", default=None,
                     help="lca_assign or gbif_plausibility output TSV (optional)")
    ap.add_argument("--out", required=True)
    # floor mode
    ap.add_argument("--amplicon")
    ap.add_argument("--negative-control-barcode")
    # filter mode
    ap.add_argument("--floor", help="floor-mode JSON output for this amplicon")
    args = ap.parse_args()

    if args.mode == "floor":
        if not args.amplicon or not args.negative_control_barcode:
            ap.error("--mode floor requires --amplicon and --negative-control-barcode")
        mode_floor(args)
    else:
        if not args.floor:
            ap.error("--mode filter requires --floor")
        mode_filter(args)


if __name__ == "__main__":
    main()
