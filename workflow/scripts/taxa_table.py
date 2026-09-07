#!/usr/bin/env python3
"""Compile the final per-sample taxon table from decontam output, joining
back against lca_assign (rank/identity), gbif_plausibility (resolved
name/range flag, where available), and config/samples.tsv (sample metadata).

Takes decontam TSVs as input and derives their sibling lca_assign/
gbif_plausibility paths by convention (results/taxonomy_decontam/{barcode}/
{amplicon}.tsv -> results/taxonomy/{barcode}/{amplicon}.tsv and
.gbif.tsv), rather than requiring Snakemake to pass three parallel expand()
lists that would need to stay in lockstep -- one file list to keep in sync,
not three. gbif_plausibility's output is OPTIONAL per barcode (it needs a
resolvable country in samples.tsv, decontam doesn't) -- missing gbif
columns are left blank, not an error; same for sample metadata (a barcode
missing from samples.tsv gets blank sample_id/site/country/plant_species
rather than blocking the whole table -- this table is meant to be
manually reviewed, gaps should be visible, not silently dropped).

`rank`/`taxon` are the original LCA call; `reported_rank`/`resolved_taxon`
are what gbif_plausibility actually recommends reporting (it can demote a
call one rank coarser when the original rank's range is implausible for
the sample's country -- both stay in the table so a demotion is visible,
never a silent substitution).
"""
import argparse
import csv
import re
import sys
from pathlib import Path

PATH_RE = re.compile(r"results/taxonomy_decontam/(?P<barcode>[^/]+)/(?P<amplicon>[^/]+)\.tsv$")

OUT_FIELDS = [
    "barcode", "amplicon", "otu", "rank", "taxon", "reported_rank", "resolved_taxon",
    "best_identity", "total_read_support", "decontam_status",
    "gbif_status", "gbif_occurrence_count",
    "sample_id", "site", "country", "plant_species",
]


def read_tsv(path):
    if not path.exists():
        return {}
    with open(path) as fh:
        return {row["otu"]: row for row in csv.DictReader(fh, delimiter="\t")}


def load_samples(path):
    rows = {}
    with open(path) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            rows[row["barcode"]] = row
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--decontam-tsvs", nargs="+", required=True)
    ap.add_argument("--samples", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    samples = load_samples(args.samples)
    rows_out = []
    skipped = 0

    for decontam_path in args.decontam_tsvs:
        decontam_path = Path(decontam_path)
        m = PATH_RE.search(str(decontam_path))
        if not m:
            print(f"WARNING: couldn't parse barcode/amplicon from {decontam_path}, skipping",
                  file=sys.stderr)
            skipped += 1
            continue
        barcode, amplicon = m["barcode"], m["amplicon"]

        lca_path = Path(f"results/taxonomy/{barcode}/{amplicon}.tsv")
        gbif_path = Path(f"results/taxonomy/{barcode}/{amplicon}.gbif.tsv")

        decontam = read_tsv(decontam_path)
        lca = read_tsv(lca_path)
        gbif = read_tsv(gbif_path)
        sample = samples.get(barcode, {})

        for otu, drow in decontam.items():
            lrow = lca.get(otu, {})
            grow = gbif.get(otu, {})
            rows_out.append({
                "barcode": barcode,
                "amplicon": amplicon,
                "otu": otu,
                # rank/taxon: the original LCA call, untouched -- kept so a
                # demotion below is visible, never a silent substitution.
                "rank": lrow.get("rank", ""),
                "taxon": lrow.get("taxon", ""),
                # reported_rank/resolved_taxon: what to actually treat as the
                # call. gbif_plausibility can demote (e.g. species -> genus,
                # confirmed on a real case: an LCA species call whose range
                # was implausible for the sample's country) -- prefer its
                # reported_rank when gbif ran, fall back to the LCA rank when
                # it didn't (no resolvable country for this barcode yet).
                "reported_rank": grow.get("reported_rank") or lrow.get("rank", ""),
                "resolved_taxon": grow.get("resolved_taxon") or lrow.get("taxon", ""),
                "best_identity": lrow.get("best_identity", ""),
                "total_read_support": drow.get("total_read_support", ""),
                "decontam_status": drow.get("decontam_status", ""),
                "gbif_status": grow.get("gbif_status", ""),
                "gbif_occurrence_count": grow.get("gbif_occurrence_count", ""),
                "sample_id": sample.get("sample_id", ""),
                "site": sample.get("site", ""),
                "country": sample.get("country", ""),
                "plant_species": sample.get("plant_species", ""),
            })

    with open(args.out, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=OUT_FIELDS, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows_out)

    print(f"{len(rows_out)} OTU rows from {len(args.decontam_tsvs) - skipped} "
          f"barcode/amplicon files -> {args.out}", file=sys.stderr)


if __name__ == "__main__":
    main()
