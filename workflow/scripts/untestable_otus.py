#!/usr/bin/env python3
"""The OTUs whose species call congener_check.py could not test on the
standard hit list, as FASTA queries for rule deep_blast: all of them
(--out-all, searched with megablast) and those with no congener among
their hits or a list cut off inside the gap (--out-sensitive, also
searched with dc-megablast). Label sets: congener_check.UNTESTABLE /
SENSITIVE. Either file may be empty.
"""
import argparse
import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from congener_check import SENSITIVE, UNTESTABLE


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--species", required=True, help="congener_check.py output TSV")
    ap.add_argument("--otus", required=True, help="the OTU FASTA rule blast searched")
    ap.add_argument("--out-all", required=True)
    ap.add_argument("--out-sensitive", required=True)
    args = ap.parse_args()

    with open(args.species) as fh:
        checks = {r["otu"]: r["species_check"] for r in csv.DictReader(fh, delimiter="\t")}
    want_all = {otu for otu, check in checks.items() if check in UNTESTABLE}
    want_sensitive = {otu for otu, check in checks.items() if check in SENSITIVE}

    found_all = found_sensitive = 0
    keep_all = keep_sensitive = False
    with open(args.otus) as fh, open(args.out_all, "w") as out_all, \
            open(args.out_sensitive, "w") as out_sensitive:
        for line in fh:
            if line.startswith(">"):
                otu = line[1:].split()[0]
                keep_all, keep_sensitive = otu in want_all, otu in want_sensitive
                found_all += keep_all
                found_sensitive += keep_sensitive
            if keep_all:
                out_all.write(line)
            if keep_sensitive:
                out_sensitive.write(line)

    if found_all != len(want_all):
        raise SystemExit(f"{len(want_all) - found_all} untestable OTUs of {args.species} "
                         f"are not in {args.otus}")
    print(f"{found_all} untestable OTUs -> {args.out_all}; "
          f"{found_sensitive} of them also -> {args.out_sensitive}", file=sys.stderr)


if __name__ == "__main__":
    main()
