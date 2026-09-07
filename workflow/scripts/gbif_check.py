#!/usr/bin/env python3
"""Synonym resolution + range-based plausibility flag for lca.py's taxonomy
calls, via the GBIF backbone API (no auth required).

One API resolves both jobs the taxonomy.smk stub called for separately:
- `species/match` snaps a name to GBIF's accepted backbone taxon (handles
  synonyms directly), and its response already carries the matched name's
  genus/family (name + key) for free -- no extra lookup needed to demote.
- `occurrence/search?taxonKey=...&country=...&limit=0` gives a real
  occurrence count for that taxon in the sample's actual country, without
  fetching any occurrence records themselves (limit=0 -- just the count).

A species-level call that fails the range check is NOT just flagged and
left as-is -- confirmed on a real case that this matters (barcode_71,
"Eupithecia distinctaria": 3,788 GBIF records worldwide, all in Europe,
zero in Madagascar -- a real BLAST/LCA hit landing on the wrong,
geographically implausible congener because the true Malagasy organism
isn't well-represented in the reference DB). Reporting that as a species
call would be false precision. Instead: re-check ONE rank coarser (species
-> genus, using the genus GBIF's own match response already returned) and
report THAT if it passes; if the genus also fails, fall back to family
(not re-checked -- family-or-coarser is too broad for a country-occurrence
check to be informative, same reasoning CHECKED_RANKS already applies).
The original LCA rank/taxon are always kept alongside (`rank`/`taxon`,
untouched) so a demotion is visible, never a silent substitution.

A zero count at the FINAL reported rank is still a flag, not a rejection
-- GBIF coverage is uneven (Madagascar in particular is under-sampled
relative to Germany) -- surfaced for a human to look at rather than
silently dropped.

Caches name-resolution and occurrence-count lookups to disk
(--cache-dir) -- the same handful of taxa recur across many OTUs/barcodes.
"""
import argparse
import csv
import json
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

GBIF = "https://api.gbif.org/v1"
CHECKED_RANKS = {"species", "genus"}
DEMOTE_TO = {"species": "genus", "genus": "family"}


def http_get_json(url, params, retries=5, delay=0.2):
    query = urllib.parse.urlencode(params)
    full_url = f"{url}?{query}"
    last_err = None
    for attempt in range(retries):
        try:
            with urllib.request.urlopen(full_url, timeout=30) as resp:
                data = json.loads(resp.read())
            time.sleep(delay)
            return data
        except (urllib.error.URLError, urllib.error.HTTPError, TimeoutError) as e:
            last_err = e
            wait = 2 ** (attempt + 1)
            print(f"    request failed ({e}), retrying in {wait}s...", file=sys.stderr)
            time.sleep(wait)
    raise RuntimeError(f"giving up after {retries} attempts: {last_err}")


def load_cache(path):
    return json.loads(path.read_text()) if path.exists() else {}


def save_cache(path, cache):
    path.write_text(json.dumps(cache))


def resolve_name(name, cache):
    if name in cache:
        return cache[name]
    data = http_get_json(f"{GBIF}/species/match", {"name": name, "verbose": "false"})
    entry = {
        "usageKey": data.get("usageKey"),
        "canonicalName": data.get("canonicalName"),
        "matchType": data.get("matchType", "NONE"),
        "confidence": data.get("confidence", 0),
        "genus": data.get("genus"),
        "genusKey": data.get("genusKey"),
        "family": data.get("family"),
        "familyKey": data.get("familyKey"),
    }
    cache[name] = entry
    return entry


def occurrence_count(usage_key, country, cache):
    cache_key = f"{usage_key}:{country}"
    if cache_key in cache:
        return cache[cache_key]
    data = http_get_json(f"{GBIF}/occurrence/search",
                          {"taxonKey": usage_key, "country": country, "limit": 0})
    count = data.get("count", 0)
    cache[cache_key] = count
    return count


def classify(rank, taxon, country, name_cache, occ_cache):
    """Returns (reported_rank, resolved_taxon, gbif_status, gbif_occurrence_count)."""
    match = resolve_name(taxon, name_cache)
    if match["matchType"] in ("NONE", None) or match["usageKey"] is None:
        return rank, taxon, "name_unresolved", ""

    count = occurrence_count(match["usageKey"], country, occ_cache)
    if count > 0:
        return rank, match["canonicalName"] or taxon, "range_plausible", count

    # Implausible at this rank -- try one rank coarser using data already in `match`.
    demote_rank = DEMOTE_TO.get(rank)
    if demote_rank == "genus" and match["genusKey"]:
        genus_count = occurrence_count(match["genusKey"], country, occ_cache)
        if genus_count > 0:
            return "genus", match["genus"], "demoted_to_genus", genus_count
        # genus also fails -- fall through to family, same as a genus-rank call would
        if match["familyKey"]:
            return "family", match["family"], "demoted_to_family", ""
    elif demote_rank == "family" and match["familyKey"]:
        return "family", match["family"], "demoted_to_family", ""

    return rank, taxon, "range_implausible", count


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--taxonomy-tsv", required=True,
                     help="lca.py output: otu, rank, taxon, best_identity, n_hits_in_margin")
    ap.add_argument("--country", required=True,
                     help="ISO 3166-1 alpha-2 code for the sample's collection site (DE, MG, ...)")
    ap.add_argument("--cache-dir", required=True, type=Path)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    args.cache_dir.mkdir(parents=True, exist_ok=True)
    name_cache_path = args.cache_dir / "name_resolution.json"
    occ_cache_path = args.cache_dir / "occurrence_counts.json"
    name_cache = load_cache(name_cache_path)
    occ_cache = load_cache(occ_cache_path)

    rows_out = []
    with open(args.taxonomy_tsv) as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            rank, taxon = row["rank"], row["taxon"]
            if rank not in CHECKED_RANKS or not taxon:
                row["reported_rank"] = rank
                row["resolved_taxon"] = taxon
                row["gbif_status"] = "not_checked"
                row["gbif_occurrence_count"] = ""
                rows_out.append(row)
                continue

            reported_rank, resolved_taxon, status, count = classify(
                rank, taxon, args.country, name_cache, occ_cache)
            row["reported_rank"] = reported_rank
            row["resolved_taxon"] = resolved_taxon
            row["gbif_status"] = status
            row["gbif_occurrence_count"] = count
            rows_out.append(row)

    save_cache(name_cache_path, name_cache)
    save_cache(occ_cache_path, occ_cache)

    fieldnames = ["otu", "rank", "taxon", "best_identity", "n_hits_in_margin",
                  "reported_rank", "resolved_taxon", "gbif_status", "gbif_occurrence_count"]
    with open(args.out, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows_out)

    n_demoted = sum(1 for r in rows_out if r["gbif_status"].startswith("demoted_"))
    n_implausible = sum(1 for r in rows_out if r["gbif_status"] == "range_implausible")
    print(f"{len(rows_out)} OTUs checked, {n_demoted} demoted (range-implausible at their "
          f"original rank, plausible one rank coarser), {n_implausible} still flagged "
          f"range_implausible with no plausible coarser rank -> {args.out}", file=sys.stderr)


if __name__ == "__main__":
    main()
