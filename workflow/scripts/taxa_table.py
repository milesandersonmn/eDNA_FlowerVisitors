#!/usr/bin/env python3
"""Compile the final table: one row per taxon per field sample, from rule
decontam's per-sample tables (taxon_summary.py's pooled taxa plus the
decontamination flags), with the sample's metadata from config/samples.tsv
in front.

Per taxon, not per OTU: a sample's taxon pooled over all amplicon bins is
what a sample-level comparison uses, and its confidence and
decontamination flags are set at that level. Nothing is dropped:
confidence and decontam are columns to filter on, so every exclusion
stays visible. A barcode missing from samples.tsv gets blank metadata
rather than blocking the table.
"""
import argparse
import csv
import sys
from collections import Counter
from pathlib import Path

SAMPLE_FIELDS = ["barcode", "sample_id", "site", "country", "plant_species", "run_id"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--decontam-tsvs", nargs="+", required=True,
                    help="results/taxonomy/{barcode}/taxa_decontam.tsv, one per sample")
    ap.add_argument("--samples", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    with open(args.samples) as fh:
        samples = {r["barcode"]: r for r in csv.DictReader(fh, delimiter="\t")}

    rows_out, fields = [], None
    per_sample = Counter()
    for path in args.decontam_tsvs:
        barcode = Path(path).parent.name
        meta = samples.get(barcode, {})
        with open(path) as fh:
            reader = csv.DictReader(fh, delimiter="\t")
            if fields is None:
                fields = SAMPLE_FIELDS + reader.fieldnames
            for row in reader:
                out = {k: meta.get(k, "") for k in SAMPLE_FIELDS}
                out["barcode"] = barcode
                out.update(row)
                rows_out.append(out)
                per_sample[(barcode, row["decontam"] == "pass")] += 1

    with open(args.out, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fields or SAMPLE_FIELDS, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows_out)

    print(f"{len(rows_out)} taxon rows from {len(args.decontam_tsvs)} samples -> {args.out}",
          file=sys.stderr)
    for barcode in sorted({b for b, _ in per_sample}):
        print(f"    {barcode}: {per_sample[(barcode, True)]} pass, "
              f"{per_sample[(barcode, False)]} flagged", file=sys.stderr)


if __name__ == "__main__":
    main()
