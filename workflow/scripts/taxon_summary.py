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

Species calls also get a robustness class, from the per-OTU species_check
labels of congener_check.py (and its --recheck on deeper hit lists): could
the reads be a close relative instead?

  robust      the call's robust OTUs (a clear gap to every congener, close
              congeners all absent from the country, or no other species
              of the genus recorded there) hold at least --min-reads-high
              polished reads and at least as many as its ambiguous OTUs,
              or the call has robust OTUs and no others
  ambiguous   otherwise, if an OTU has a close congener that is recorded in
              the country, unnamed, not resolvable in GBIF, or of unknown
              range (no country: mock community, negative control)
  untestable  otherwise, if an OTU could not be tested
  (empty)     not a species call, a placeholder name ("sp.", BOLD BIN), or
              no polished OTU was checked

Only polished OTUs count: an unpolished OTU is one raw fast-basecalled
read, whose identity, and so its gap to a congener, mostly reflects
basecall error. The majority of reads decides, not any single OTU: the
OTUs of one species scatter around the gap threshold (barcode_86
Eristalis tenax, bin LCO_CFMRa: 20,488 reads in OTUs with E. gomojunovae
2.78% behind, 2,603 in OTUs whose nearest congener is 3.11% behind), so
a large call always has OTUs on both sides. barcode_71 Eupithecia
distinctaria (33,101 robust reads, 65 with unnamed Eupithecia BINs close
behind) is robust; barcode_79 Stictopleurus punctatonervosus (1,231
robust, 538,729 with an unnamed Stictopleurus sp. close behind) is
ambiguous. Untested reads count for neither side, and below the read
floor a few robust reads do not outweigh ambiguous or untested ones.
robust_reads / ambiguous_reads / untestable_reads are the polished reads
behind each class, and close_congeners lists the congeners that make OTUs
of the call ambiguous (the 10 closest), each with its state and its
smallest gap behind the call (identity points): the alternatives to an ambiguous call,
possibly a second species beside a robust one.
"""
import argparse
import csv
import os
import sys
from collections import Counter, defaultdict

RANGE_FLAGS = {"range_implausible", "range_marginal"}

# congener_check.py's species_check labels, by what they say about the call.
# A label missing here stops the run rather than going unclassified.
ROBUSTNESS = {
    "clear_gap": "robust",
    "close_congener_absent_from_country": "robust",
    "no_congener_in_country": "robust",
    "close_congener_in_country": "ambiguous",
    "close_unnamed_congener": "ambiguous",
    "close_congener_unverified": "ambiguous",
    "close_congener_country_unknown": "ambiguous",
    "no_congener_in_hits": "untestable",
    "hits_saturated_by_species": "untestable",
    "hits_truncated_within_gap": "untestable",
    "placeholder_name": None,
    "not_species": None,
    "": None,
}
CLASSES = ("robust", "ambiguous", "untestable")
# close_congeners states that leave an OTU ambiguous ("absent" does not)
OPEN_STATES = {"in", "unnamed", "unverified", "unknown"}


def robustness(reads, floor):
    """A call's class from the polished reads of its OTUs in each class."""
    robust, ambiguous, untestable = (reads[c] for c in CLASSES)
    if robust and ((robust >= floor and robust >= ambiguous) or not (ambiguous or untestable)):
        return "robust"
    if ambiguous:
        return "ambiguous"
    if untestable:
        return "untestable"
    return ""


def open_congeners(row):
    """(name, state, gap) for each close congener leaving an OTU ambiguous.
    close_congeners holds "name identity state" entries; the gap is the
    called species' best identity (nearest congener's identity + its gap)
    minus the congener's."""
    try:
        self_best = float(row["nearest_congener_identity"]) + float(row["congener_gap"])
    except (KeyError, ValueError):
        self_best = None
    out = []
    for entry in filter(None, row.get("close_congeners", "").split("; ")):
        name, identity, state = entry.rsplit(" ", 2)
        if state in OPEN_STATES:
            out.append((name, state, None if self_best is None else self_best - float(identity)))
    return out


def format_congeners(alternatives, limit=10):
    """The closest `limit`, then a count of the rest (all of them are in the
    per-OTU close_congeners of the confidence tables)."""
    def key(item):
        name, (state, gap) = item
        return (gap is None, gap if gap is not None else 0.0, name)
    ranked = sorted(alternatives.items(), key=key)
    listed = [f"{name} ({state}" + (f", {gap:.2f}%)" if gap is not None else ")")
              for name, (state, gap) in ranked[:limit]]
    if len(ranked) > limit:
        listed.append(f"+{len(ranked) - limit} more")
    return "; ".join(listed)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--confidence", nargs="+", required=True,
                    help="all {amplicon}.confidence.tsv files of one barcode")
    ap.add_argument("--min-reads-high", type=int, required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    agg = defaultdict(lambda: {"reads": 0, "polished_reads": 0, "otus": 0,
                               "high_otus": 0, "bins": set(), "range_flag": False,
                               "best_identity": 0.0, "class_reads": Counter(),
                               "alternatives": {}})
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

                label = row.get("species_check", "")
                if label not in ROBUSTNESS:
                    raise SystemExit(f"unknown species_check {label!r} in {path} "
                                     f"(OTU {row['otu']}): add it to ROBUSTNESS")
                cls = ROBUSTNESS[label]
                if row["rank"] != "species" or cls is None or row["representative"] != "polished":
                    continue
                a["class_reads"][cls] += n
                if cls == "ambiguous":
                    for name, state, gap in open_congeners(row):
                        prev = a["alternatives"].get(name)
                        if prev is None or (gap is not None and (prev[1] is None or gap < prev[1])):
                            a["alternatives"][name] = (state, gap)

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
        row = {"rank": rank, "taxon": taxon, "total_reads": a["reads"],
               "polished_reads": a["polished_reads"], "n_otus": a["otus"],
               "n_high_otus": a["high_otus"], "n_bins": len(a["bins"]),
               "bins": ",".join(sorted(a["bins"])),
               "best_identity": f"{a['best_identity']:.4f}",
               "confidence": confidence, "confidence_reason": reason,
               "robustness": "", "robust_reads": "", "ambiguous_reads": "",
               "untestable_reads": "", "close_congeners": ""}
        if rank == "species":
            row.update(robustness=robustness(a["class_reads"], args.min_reads_high),
                       robust_reads=a["class_reads"]["robust"],
                       ambiguous_reads=a["class_reads"]["ambiguous"],
                       untestable_reads=a["class_reads"]["untestable"],
                       close_congeners=format_congeners(a["alternatives"]))
        rows.append(row)
    rows.sort(key=lambda r: (-r["total_reads"], r["rank"], r["taxon"]))

    fields = ["rank", "taxon", "total_reads", "polished_reads", "n_otus", "n_high_otus",
              "n_bins", "bins", "best_identity", "confidence", "confidence_reason",
              "robustness", "robust_reads", "ambiguous_reads", "untestable_reads",
              "close_congeners"]
    with open(args.out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t")
        w.writeheader()
        w.writerows(rows)

    n_pooled = sum(1 for r in rows if r["confidence_reason"] == "pooled")
    n_high = sum(1 for r in rows if r["confidence"] == "high")
    classes = Counter(r["robustness"] for r in rows if r["robustness"])
    print(f"{len(rows)} taxa, {n_high} high-confidence ({n_pooled} only through pooling); "
          f"species calls: " + ", ".join(f"{c} {classes[c]}" for c in CLASSES)
          + f" -> {args.out}", file=sys.stderr)


if __name__ == "__main__":
    main()
