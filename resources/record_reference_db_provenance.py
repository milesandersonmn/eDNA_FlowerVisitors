#!/usr/bin/env python3
"""Append a reference-DB build record to docs/data_catalogue.md.
Called by build_reference_db.sh -- keeps the provenance note in sync with
what was actually fetched, rather than hand-maintained and drifting."""
import argparse
import datetime
import json


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--summary", required=True)
    ap.add_argument("--catalogue", required=True)
    args = ap.parse_args()

    summary = json.load(open(args.summary))
    date = datetime.date.today().isoformat()

    lines = [
        "",
        f"## Reference DB build ({date})",
        "",
        "Source: NCBI `nuccore` via E-utilities (see `resources/build_reference_db.py`).",
        "Scope: Insecta -- matches the primer panel's taxonomic target, not the",
        "sample sites. No geographic restriction at fetch time: this project spans",
        "both German and Madagascar sites, and NCBI's country metadata is too",
        "inconsistent to restrict on reliably -- geographic plausibility is checked",
        "per sample downstream, in `workflow/rules/taxonomy.smk`, not baked into",
        "this database. Barcode-length records only (length-filtered per marker;",
        "mitogenomes/whole genomes excluded). Raw GenBank submissions, not",
        "species-verified the way BOLD's vouchered barcodes are -- known",
        "limitation, revisit if it causes LCA misassignment.",
        "",
        "| marker | query | records |",
        "|---|---|---|",
    ]
    for name, info in summary.items():
        term = info["term"].replace("|", "\\|")
        lines.append(f"| {name} | `{term}` | {info['count']} |")
    lines.append("")

    with open(args.catalogue, "a") as f:
        f.write("\n".join(lines))
    print(f"appended reference DB provenance to {args.catalogue}")


if __name__ == "__main__":
    main()
