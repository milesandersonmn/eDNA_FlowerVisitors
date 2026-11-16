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

species_check values (flag only, never changes rank/taxon or filters):
  clear_gap                          gap >= --min-gap
  close_congener_absent_from_country gap small, but congener not recorded in country
  close_congener_in_country          gap small AND congener recorded in country -> ambiguous
  close_unnamed_congener             gap small, congener is a placeholder (BOLD BIN,
                                     "sp."), may or may not be the same species
  close_congener_unverified          gap small, congener not resolvable in GBIF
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
Ties between congeners at equal identity go to the first-seen hit; a named
species is not preferred over a placeholder deliberately.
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
    hits = defaultdict(list)
    with open(blast_tsv) as fh:
        for line in fh:
            if not line.strip():
                continue
            q, s, pid, cov = line.rstrip("\n").split("\t")
            if float(cov) / 100.0 >= min_query_coverage:
                hits[q].append((clean_acc(s), float(pid)))
    return hits


def nearest_congener(taxon, hits, acc2taxid, taxid2lineage):
    """-> (self_best_pid, congener_name, congener_pid) ; None where absent."""
    genus = taxon.split()[0]
    self_best, best_cong = None, None
    for acc, pid in hits:
        lin = taxid2lineage.get(str(acc2taxid.get(acc)), {})
        sp = lin.get("species")
        if not sp:
            continue
        if sp == taxon:
            self_best = pid if self_best is None else max(self_best, pid)
        elif lin.get("genus") == genus and (best_cong is None or pid > best_cong[1]):
            best_cong = (sp, pid)
    if best_cong is None:
        return self_best, None, None
    return self_best, best_cong[0], best_cong[1]


def congener_in_country(name, country, name_cache, occ_cache):
    """True/False if GBIF resolves `name` to a species; None if it can't."""
    match = gbif_check.resolve_name(name, name_cache)
    if (match.get("usageKey") is None or (match.get("rank") or "").upper() != "SPECIES"
            or match.get("canonicalName") != name):
        return None
    return gbif_check.occurrence_count(match["usageKey"], country, occ_cache) > 0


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
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    acc2taxid = json.loads((args.lineage_cache_dir / "accession2taxid.json").read_text())
    taxid2lineage = json.loads((args.lineage_cache_dir / "taxid2lineage.json").read_text())
    hits = load_hits(args.blast_tsv, args.min_query_coverage)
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
                                              "congener_gap", "species_check"]
            for row in reader:
                reported = row.get("reported_rank") or row["rank"]
                taxon = row["taxon"]
                cong, cong_pid, gap, check = "", "", "", "not_species"
                if reported == "species" and row["rank"] == "species" and taxon:
                    otu_hits = hits.get(row["otu"], [])
                    self_best, name, pid = nearest_congener(
                        taxon, otu_hits, acc2taxid, taxid2lineage)
                    if not gbif_check.is_binomial(taxon):
                        # "Thysanoptera sp. A_138" etc. -- no genus to compare within
                        check = "placeholder_name"
                    elif name is None and otu_hits and all(
                            taxid2lineage.get(str(acc2taxid.get(a)), {}).get("species") == taxon
                            for a, _ in otu_hits):
                        # every hit is the called species: congeners may exist in the
                        # DB but were cut off by max_hits_per_query
                        check = "hits_saturated_by_species"
                    elif name is None or self_best is None:
                        check = "no_congener_in_hits"
                    else:
                        cong, cong_pid = name, f"{pid:.2f}"
                        g = self_best - pid
                        gap = f"{g:.2f}"
                        if g >= min_gap_pct:
                            check = "clear_gap"
                        elif not gbif_check.is_binomial(name):
                            check = "close_unnamed_congener"
                        elif not args.country:
                            check = "close_congener_country_unknown"
                        else:
                            present = congener_in_country(name, args.country,
                                                          name_cache, occ_cache)
                            check = {True: "close_congener_in_country",
                                     False: "close_congener_absent_from_country",
                                     None: "close_congener_unverified"}[present]
                row["nearest_congener"] = cong
                row["nearest_congener_identity"] = cong_pid
                row["congener_gap"] = gap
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
