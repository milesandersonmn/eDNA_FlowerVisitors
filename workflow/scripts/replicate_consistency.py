#!/usr/bin/env python3
"""Cross-replicate consistency check for a sample replicated across multiple
barcodes (e.g. the mock community: 10 barcodes, same intended input).

A taxon genuinely present in the input should show up across most or all
replicates, since they all started from the same material. Noise, barcode
crosstalk, chimera artifacts, stray misassignment, has no reason to be
consistent across replicates; it's incidental to whatever happened to leak
into THAT specific barcode's reads. So replicate count (how many of N
barcodes a taxon appears in at all) is a real, independent signal for
separating likely-true detections from likely-noise ones, standard
practice in metabarcoding QC (requiring presence across replicates to
retain an OTU).

This is NOT a substitute for a dedicated negative control: it gives a
RELATIVE consistency signal specific to this replicated sample, not an
ABSOLUTE noise ceiling applicable to an unreplicated field sample on a
different run. Treat it as a second, independent check to compare against
the real negative-control-derived floor once available, not a replacement
for it.

Also not proof of ground truth on its own: a taxon consistent across all
replicates could be a real input species, OR a contaminant shared across
the whole batch (a common reagent contaminant, for instance). High
replicate count is evidence of being real, not confirmation -- that still
needs the actual known species list.

Pools across amplicon bins within a barcode: a taxon counts as "present"
in a replicate if it was detected via ANY primer pair in that barcode,
since the question is "was this organism in the input", not "did this one
primer pair happen to catch it".
"""
import argparse
import csv
import re
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
import decontam  # reuse the already-validated OTU -> raw-read-support traceback

PATH_RE = re.compile(r"results/taxonomy/(?P<barcode>[^/]+)/(?P<amplicon>[^/]+)\.tsv$")
CHECKED_RANKS = {"species", "genus"}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--taxonomy-tsvs", nargs="+", required=True,
                     help="all results/taxonomy/{barcode}/{amplicon}.tsv files across the "
                          "replicate set (one barcode = one replicate)")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    # taxon -> {barcode -> total_read_support across whichever bins it showed up in}
    presence = defaultdict(lambda: defaultdict(int))
    all_barcodes = set()

    for tsv_path in args.taxonomy_tsvs:
        m = PATH_RE.search(str(tsv_path))
        if not m:
            print(f"WARNING: couldn't parse barcode/amplicon from {tsv_path}, skipping",
                  file=sys.stderr)
            continue
        barcode, amplicon = m["barcode"], m["amplicon"]
        all_barcodes.add(barcode)

        clstr_path = f"results/otus/{barcode}/{amplicon}.fasta.clstr"
        consensus_clean_path = f"results/consensus_clean/{barcode}/{amplicon}.fasta"
        try:
            clstr = decontam.parse_clstr(clstr_path)
            sizes = decontam.parse_sizes(consensus_clean_path)
            support = decontam.total_read_support(clstr, sizes)
        except FileNotFoundError:
            support = {}

        with open(tsv_path) as f:
            for row in csv.DictReader(f, delimiter="\t"):
                rank = row.get("reported_rank") or row.get("rank")
                taxon = row.get("resolved_taxon") or row.get("taxon")
                if rank not in CHECKED_RANKS or not taxon:
                    continue
                presence[taxon][barcode] += support.get(row["otu"], 0)

    n_replicates = len(all_barcodes)
    rows = []
    for taxon, by_barcode in presence.items():
        n_present = len(by_barcode)
        total_reads = sum(by_barcode.values())
        rows.append({
            "taxon": taxon,
            "n_replicates_present": n_present,
            "n_replicates_total": n_replicates,
            "total_read_support": total_reads,
            "mean_read_support_when_present": round(total_reads / n_present, 1),
            "barcodes_present": ",".join(sorted(by_barcode)),
        })

    rows.sort(key=lambda r: (-r["n_replicates_present"], -r["total_read_support"]))

    with open(args.out, "w", newline="") as f:
        fieldnames = ["taxon", "n_replicates_present", "n_replicates_total",
                      "total_read_support", "mean_read_support_when_present",
                      "barcodes_present"]
        writer = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)

    n_consistent = sum(1 for r in rows if r["n_replicates_present"] >= n_replicates * 0.8)
    n_singleton = sum(1 for r in rows if r["n_replicates_present"] == 1)
    print(f"{len(rows)} distinct taxa across {n_replicates} replicates: "
          f"{n_consistent} in >=80% of replicates, {n_singleton} in only 1 -> {args.out}",
          file=sys.stderr)


if __name__ == "__main__":
    main()
