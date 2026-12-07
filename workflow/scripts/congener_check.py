#!/usr/bin/env python3
"""Species-call robustness check: how far behind is the nearest congener?

For every OTU reported at species rank, compares its best BLAST identity to
the called species against its best identity to any OTHER species of the
same genus (coverage-filtered exactly as lca.py filters hits). lca.py's
lca_margin already guarantees no congener sits within the margin (else the
LCA would have climbed to genus), so this asks the next question: is the
congener merely just outside the margin, or clearly separated?

Why this exists, from the mock community (docs/mock_community_validation.md):
both wrong species calls there (Tabanus sapporoenus, Catocala aholibah) were
polished OTUs at 99-100% identity with a congener only ~0.6-0.7% behind --
but so were several CORRECT calls (Catocala sponsa 0.6-1.0%, Bombus
ruderarius 1.25% vs B. humilis). A small gap therefore means AMBIGUOUS, not
wrong. What separated the two wrong mock calls was geography (both
non-European), so a close congener is additionally checked against the
sample's country via GBIF: if it has no in-country records it is not a
realistic alternative; if it does, the species name is genuinely ambiguous.

EVERY congener within --min-gap is checked, not just the nearest one, and
the most cautious result wins (in country > unnamed > unverified > absent;
without --country a named congener outranks an unnamed one).
Checking only the nearest let BLAST's hit order decide ties and ignored a
second close congener: barcode_79's Stictopleurus punctatonervosus (540k
reads) read "absent from country" via S. minutus although an unnamed
Stictopleurus sp. ties it at 98.8%, and Lygus gemellatus did so via
L. borealis although L. pratensis (common in Germany) ties it. 665 of 675
"absent" OTUs in barcodes 71/53/79/86 had such a second close congener.

"Absent" also needs the hit list to reach the gap. When BLAST returned the
full --max-hits subjects and the last of them is still within --min-gap of
the called species, congeners inside the gap may have been cut off: the
Stictopleurus list above is 50 hits, all >= 98.77%, while the database
holds three German congeners (S. abutilon, S. crassicornis, S. pictus)
that never appear. Such OTUs get hits_truncated_within_gap, not "absent".

species_check values (flag only, never changes rank/taxon or filters):
  clear_gap                          gap >= --min-gap
  close_congener_absent_from_country gap small, but no close congener recorded in country
                                     and the hit list reaches past the gap
  hits_truncated_within_gap          every close congener seen is absent from the country,
                                     but the hit list was cut off inside the gap --
                                     untestable
  close_congener_in_country          gap small AND a close congener recorded in country
                                     -> ambiguous
  close_unnamed_congener             gap small, a close congener is a placeholder (BOLD
                                     BIN, "sp."), may or may not be the same species
  close_congener_unverified          gap small, a close congener not resolvable in GBIF
  close_congener_country_unknown     gap small, no --country (e.g. mock community)
  no_congener_in_hits                hits include other genera but no other species of
                                     this genus -- untestable here; likely the DB lacks
                                     close congeners (BOLD-only records, etc.)
  hits_saturated_by_species          every hit is the called species -- congeners may
                                     exist but were cut off by max_hits_per_query
  placeholder_name                   called "species" is a placeholder (BOLD BIN, "sp.")
  not_species                        OTU not reported at species rank

Per-OTU, not per-taxon: one taxon split across many OTUs/bins can mix
results (e.g. barcode_71 Eupithecia distinctaria: 6 OTUs clear_gap, 103
no_congener_in_hits). A per-taxon summary should take the most informative
OTU result, not the majority.

Output columns: nearest_congener / nearest_congener_identity / congener_gap
describe the nearest congener (ties broken toward the most cautious, then
by name); close_congeners lists every congener within --min-gap with its
state (in / absent / unnamed / unverified / unknown).
"""
import argparse
import csv
import json
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
import gbif_check  # reuse resolve_name / occurrence_count / caches / is_binomial


def clean_acc(sseqid):
    return sseqid.split("|")[1] if "|" in sseqid else sseqid


def load_hits(blast_tsv, min_query_coverage):
    """-> (coverage-filtered hits per query,
           per query: (distinct subjects returned, identity of the weakest one)).

    A subject's identity is its best HSP's: BLAST ranks subjects by their
    best HSP, so a weak secondary HSP says nothing about where the list
    was cut off."""
    hits = defaultdict(list)
    subject_best = defaultdict(dict)
    with open(blast_tsv) as fh:
        for line in fh:
            if not line.strip():
                continue
            q, s, pid, cov = line.rstrip("\n").split("\t")
            subject_best[q][s] = max(subject_best[q].get(s, 0.0), float(pid))
            if float(cov) / 100.0 >= min_query_coverage:
                hits[q].append((clean_acc(s), float(pid)))
    return hits, {q: (len(b), min(b.values())) for q, b in subject_best.items()}


def congeners_by_identity(taxon, hits, acc2taxid, taxid2lineage):
    """-> (self_best_pid or None, {congener species: best pid})."""
    genus = taxon.split()[0]
    self_best, congeners = None, {}
    for acc, pid in hits:
        lin = taxid2lineage.get(str(acc2taxid.get(acc)), {})
        sp = lin.get("species")
        if not sp:
            continue
        if sp == taxon:
            self_best = pid if self_best is None else max(self_best, pid)
        elif lin.get("genus") == genus:
            congeners[sp] = max(congeners.get(sp, pid), pid)
    return self_best, congeners


# most cautious first: a close congener's state decides the label in this order.
# A named congener of unknown range (no --country) may well be in the country,
# so it ranks with "in", ahead of an unnamed one.
CAUTION = {"in": 0, "unknown": 1, "unnamed": 2, "unverified": 3, "absent": 4}
CHECK_FOR_STATE = {"in": "close_congener_in_country",
                   "unnamed": "close_unnamed_congener",
                   "unknown": "close_congener_country_unknown",
                   "unverified": "close_congener_unverified",
                   "absent": "close_congener_absent_from_country"}


def congener_in_country(name, country, name_cache, occ_cache):
    """True/False if GBIF resolves `name` to a species; None if it can't."""
    match = gbif_check.resolve_name(name, name_cache)
    if (match.get("usageKey") is None or (match.get("rank") or "").upper() != "SPECIES"
            or match.get("canonicalName") != name):
        return None
    return gbif_check.occurrence_count(match["usageKey"], country, occ_cache) > 0


def congener_state(name, country, name_cache, occ_cache):
    if not gbif_check.is_binomial(name):
        return "unnamed"
    if not country:
        return "unknown"
    return {True: "in", False: "absent", None: "unverified"}[
        congener_in_country(name, country, name_cache, occ_cache)]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--blast-tsv", required=True)
    ap.add_argument("--taxonomy", required=True,
                    help="gbif_plausibility (or lca_assign) output TSV")
    ap.add_argument("--lineage-cache-dir", required=True, type=Path,
                    help="lca.py's cache dir (accession2taxid.json, taxid2lineage.json)")
    ap.add_argument("--gbif-cache-dir", required=True, type=Path)
    ap.add_argument("--country", default=None,
                    help="ISO alpha-2; omit when the sample has no collection site")
    ap.add_argument("--min-query-coverage", type=float, required=True)
    ap.add_argument("--min-gap", type=float, required=True,
                    help="identity gap (fraction, e.g. 0.03) counted as clearly separated")
    ap.add_argument("--max-hits", type=int, required=True,
                    help="-max_target_seqs the BLAST step used (taxonomy.max_hits_per_query)")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    acc2taxid = json.loads((args.lineage_cache_dir / "accession2taxid.json").read_text())
    taxid2lineage = json.loads((args.lineage_cache_dir / "taxid2lineage.json").read_text())
    hits, returned = load_hits(args.blast_tsv, args.min_query_coverage)
    min_gap_pct = args.min_gap * 100.0

    args.gbif_cache_dir.mkdir(parents=True, exist_ok=True)
    name_cache_path = args.gbif_cache_dir / "name_resolution.json"
    occ_cache_path = args.gbif_cache_dir / "occurrence_counts.json"

    rows = []
    counts = defaultdict(int)
    with gbif_check.CacheLock(name_cache_path), gbif_check.CacheLock(occ_cache_path):
        name_cache = gbif_check.load_cache(name_cache_path)
        occ_cache = gbif_check.load_cache(occ_cache_path)

        with open(args.taxonomy) as f:
            reader = csv.DictReader(f, delimiter="\t")
            fieldnames = reader.fieldnames + ["nearest_congener", "nearest_congener_identity",
                                              "congener_gap", "close_congeners",
                                              "species_check"]
            for row in reader:
                reported = row.get("reported_rank") or row["rank"]
                taxon = row["taxon"]
                cong, cong_pid, gap, close_list, check = "", "", "", "", "not_species"
                if reported == "species" and row["rank"] == "species" and taxon:
                    otu_hits = hits.get(row["otu"], [])
                    self_best, congeners = congeners_by_identity(
                        taxon, otu_hits, acc2taxid, taxid2lineage)
                    if not gbif_check.is_binomial(taxon):
                        # "Thysanoptera sp. A_138" etc. -- no genus to compare within
                        check = "placeholder_name"
                    elif not congeners and otu_hits and all(
                            taxid2lineage.get(str(acc2taxid.get(a)), {}).get("species") == taxon
                            for a, _ in otu_hits):
                        # every hit is the called species: congeners may exist in the
                        # DB but were cut off by max_hits_per_query
                        check = "hits_saturated_by_species"
                    elif not congeners or self_best is None:
                        check = "no_congener_in_hits"
                    else:
                        close = {c: p for c, p in congeners.items()
                                 if self_best - p < min_gap_pct}
                        states = {c: congener_state(c, args.country, name_cache, occ_cache)
                                  for c in close}
                        if close:
                            check = CHECK_FOR_STATE[min(states.values(), key=CAUTION.get)]
                            name, pid = min(close.items(), key=lambda kv: (
                                -kv[1], CAUTION[states[kv[0]]], kv[0]))
                            n_returned, lowest = returned[row["otu"]]
                            if (check == "close_congener_absent_from_country"
                                    and n_returned >= args.max_hits
                                    and self_best - lowest < min_gap_pct):
                                # list cut off inside the gap: an in-country congener
                                # may sit just below the last hit returned
                                check = "hits_truncated_within_gap"
                        else:
                            check = "clear_gap"
                            name, pid = min(congeners.items(), key=lambda kv: (-kv[1], kv[0]))
                        cong, cong_pid, gap = name, f"{pid:.2f}", f"{self_best - pid:.2f}"
                        close_list = "; ".join(
                            f"{c} {p:.2f} {states[c]}"
                            for c, p in sorted(close.items(), key=lambda kv: (-kv[1], kv[0])))
                row["nearest_congener"] = cong
                row["nearest_congener_identity"] = cong_pid
                row["congener_gap"] = gap
                row["close_congeners"] = close_list
                row["species_check"] = check
                counts[check] += 1
                rows.append(row)

        gbif_check.save_cache(name_cache_path, name_cache)
        gbif_check.save_cache(occ_cache_path, occ_cache)

    with open(args.out, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)

    summary = ", ".join(f"{k}={v}" for k, v in sorted(counts.items()) if k != "not_species")
    print(f"{len(rows)} OTUs; species-rank checks: {summary or 'none'} -> {args.out}",
          file=sys.stderr)


if __name__ == "__main__":
    main()
