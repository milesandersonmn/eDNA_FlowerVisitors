#!/usr/bin/env python3
"""Per-sample taxon summary: pool each taxon's OTUs across all amplicon bins.

confidence_tier judges every OTU on its own, so a taxon whose reads are
split over many small clusters (several primer bins, plus 1-2 read
clusters too small to polish) is flagged low everywhere even when the
sample holds plenty of reads for it. This pools per (rank, taxon) within
one barcode and re-applies the read floor to the pooled total.

Pooling is restricted to taxa with at least one POLISHED OTU. Taxa made
entirely of unpolished single reads stay low: on the fast-basecalled
field data their family names are weak (barcode_71 had ~50 such families
that pooling would have lifted, several implausible for Germany), and on
the mock community the polished restriction lifted 37 correct names
against 5 wrong (all 5 the Zodion/Eupeodes signals, possibly real DNA).
Range flags carry over: any range_implausible / range_marginal OTU keeps
the pooled taxon low. Flags only -- nothing is dropped.
"""
import argparse
import csv
import os
import sys
from collections import defaultdict

RANGE_FLAGS = {"range_implausible", "range_marginal"}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--confidence", nargs="+", required=True,
                    help="all {amplicon}.confidence.tsv files of one barcode")
    ap.add_argument("--min-reads-high", type=int, required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    agg = defaultdict(lambda: {"reads": 0, "polished_reads": 0, "otus": 0,
                               "high_otus": 0, "bins": set(), "range_flag": False,
                               "best_identity": 0.0})
    for path in args.confidence:
        amplicon = os.path.basename(path).split(".")[0]
        with open(path) as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                if not row["taxon"]:
                    continue
                a = agg[(row["rank"], row["taxon"])]
                n = int(row["total_read_support"])
                a["reads"] += n
                a["otus"] += 1
                a["bins"].add(amplicon)
                a["best_identity"] = max(a["best_identity"], float(row["best_identity"]))
                if row["representative"] == "polished":
                    a["polished_reads"] += n
                if row["confidence"] == "high":
                    a["high_otus"] += 1
                if row.get("gbif_status") in RANGE_FLAGS:
                    a["range_flag"] = True

    rows = []
    for (rank, taxon), a in agg.items():
        if a["high_otus"]:
            confidence, reason = "high", "high_otu"
        elif a["range_flag"]:
            confidence, reason = "low", "range_flag"
        elif a["reads"] < args.min_reads_high:
            confidence, reason = "low", "below_read_floor"
        elif a["polished_reads"] == 0:
            confidence, reason = "low", "unpolished_only"
        else:
            confidence, reason = "high", "pooled"
        rows.append({"rank": rank, "taxon": taxon, "total_reads": a["reads"],
                     "polished_reads": a["polished_reads"], "n_otus": a["otus"],
                     "n_high_otus": a["high_otus"], "n_bins": len(a["bins"]),
                     "bins": ",".join(sorted(a["bins"])),
                     "best_identity": f"{a['best_identity']:.4f}",
                     "confidence": confidence, "confidence_reason": reason})
    rows.sort(key=lambda r: (-r["total_reads"], r["rank"], r["taxon"]))

    fields = ["rank", "taxon", "total_reads", "polished_reads", "n_otus", "n_high_otus",
              "n_bins", "bins", "best_identity", "confidence", "confidence_reason"]
    with open(args.out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t")
        w.writeheader()
        w.writerows(rows)

    n_pooled = sum(1 for r in rows if r["confidence_reason"] == "pooled")
    n_high = sum(1 for r in rows if r["confidence"] == "high")
    print(f"{len(rows)} taxa, {n_high} high-confidence ({n_pooled} only through pooling) "
          f"-> {args.out}", file=sys.stderr)


if __name__ == "__main__":
    main()
