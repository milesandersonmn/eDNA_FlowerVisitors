#!/usr/bin/env python3
"""Confidence tiering for taxon calls on an UNREPLICATED sample (no sibling
barcodes to check consistency against, unlike the mock community).

Three independent, already-computed signals, combined as a visible flag,
never a silent drop:
- read abundance (total read support, summed across the OTU's merged
  consensuses -- reuses decontam.py's already-validated parse_clstr /
  parse_sizes / total_read_support)
- the LCA identity ceiling (already baked into `rank`/`taxon` by lca.py --
  nothing extra to check here, the rank itself already reflects it)
- GBIF range plausibility (gbif_status, when a .gbif.tsv is given):
  range_implausible, or range_marginal (in-country records exist but the
  taxon's records are overwhelmingly on another continent)
- whether the OTU's representative was polished (racon/medaka) or passed
  through unpolished as a raw read -- an unpolished OTU's identity, and so
  its identity-capped rank, mostly reflects basecall error

This is NOT a substitute for a negative-control-derived noise floor
(decontam.py's job once config.decontam.negative_control_barcode is set).
It is what's available for an unreplicated field sample in the meantime,
and it has a real, demonstrated limit, not just a theoretical one: on the
mock community, two confirmed real detections (Cetonia aurata, Megachile
pilidens) sat at exactly 1 read -- statistically identical, on every
signal checked (abundance, identity, LCA-margin hit count, cross-bin
presence), to one unconfirmed case (Seladonia leucahenea) in the same
dataset. No threshold on these signals resolves that ambiguity; it only
separates the bulk of clear noise from the bulk of clear signal. See
docs/mock_community_validation.md. That's why this script tiers and flags
rather than filters -- a single low-confidence row might be a genuine
rare detection or might be noise, and nothing here can tell which.
"""
import argparse
import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
import decontam  # reuse the already-validated OTU -> raw-read-support traceback


def representative_status(consensus_clean_path):
    """otu -> "polished"/"unpolished", from polish_clusters.py's header tag.
    Unpolished = cluster below polish.min_reads, passed through as a single
    raw read; its best-hit identity mostly reflects basecall error, not
    taxonomic distance (mock community: 529/538 OTUs under 95% identity
    were unpolished), so its rank/identity aren't comparable to a
    polished OTU's."""
    status = {}
    with open(consensus_clean_path) as fh:
        for line in fh:
            if line.startswith(">"):
                header = line[1:].strip()
                status[header.split()[0]] = "unpolished" if "unpolished" in header else "polished"
    return status


def classify(total_reads, gbif_status, representative, min_reads_high):
    reasons = []
    if total_reads < min_reads_high:
        reasons.append("below_read_floor")
    if gbif_status == "range_implausible":
        reasons.append("range_implausible")
    if gbif_status == "range_marginal":
        # in-country records exist but almost all of the taxon's records are on
        # another continent -- see gbif_check.py's docstring (Catocala aholibah)
        reasons.append("range_marginal")
    if representative == "unpolished":
        reasons.append("unpolished_representative")
    confidence = "high" if not reasons else "low"
    return confidence, ",".join(reasons) if reasons else "pass"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--clstr", required=True)
    ap.add_argument("--consensus-clean", required=True)
    ap.add_argument("--taxonomy", required=True,
                     help="lca_assign or gbif_plausibility output TSV")
    ap.add_argument("--min-reads-high", type=int, required=True,
                     help="provisional floor, NOT validated against a real "
                          "negative control -- see module docstring")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    clstr = decontam.parse_clstr(args.clstr)
    sizes = decontam.parse_sizes(args.consensus_clean)
    support = decontam.total_read_support(clstr, sizes)
    rep_status = representative_status(args.consensus_clean)

    rows = []
    n_high = 0
    with open(args.taxonomy) as f:
        reader = csv.DictReader(f, delimiter="\t")
        fieldnames = reader.fieldnames + ["total_read_support", "representative",
                                          "confidence", "confidence_reason"]
        for row in reader:
            total_reads = support.get(row["otu"], 0)
            gbif_status = row.get("gbif_status")  # absent if no .gbif.tsv given -- fine, just skips that check
            representative = rep_status.get(row["otu"], "unknown")
            confidence, reason = classify(total_reads, gbif_status, representative,
                                          args.min_reads_high)
            if confidence == "high":
                n_high += 1
            row["total_read_support"] = total_reads
            row["representative"] = representative
            row["confidence"] = confidence
            row["confidence_reason"] = reason
            rows.append(row)

    with open(args.out, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)

    print(f"{len(rows)} OTUs, {n_high} high-confidence, {len(rows) - n_high} flagged "
          f"low-confidence (min_reads_high={args.min_reads_high}) -> {args.out}",
          file=sys.stderr)


if __name__ == "__main__":
    main()
