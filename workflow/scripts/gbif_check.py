#!/usr/bin/env python3
"""Synonym resolution + range-based plausibility flag for lca.py's taxonomy
calls, via the GBIF backbone API (no auth required).

One API resolves both jobs the taxonomy.smk stub called for separately:
- `species/match` snaps a name to GBIF's accepted backbone taxon (handles
  synonyms directly -- if lca.py assigned a name GBIF treats as a synonym,
  this reports the currently-accepted name instead).
- `occurrence/search?taxonKey=...&country=...&limit=0` gives a real
  occurrence count for that taxon in the sample's actual country, without
  fetching any occurrence records themselves (limit=0 -- just the count).

A zero count is a FLAG, not a rejection -- GBIF coverage is uneven
(Madagascar in particular is under-sampled relative to Germany), so this
surfaces implausible-range calls for a human to look at rather than
silently dropping them. Only species/genus calls are checked; family-or-
coarser LCA calls are too broad for a country-occurrence check to be
informative and are passed through unchecked.

Caches both name-resolution and occurrence-count lookups to disk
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
                row["resolved_taxon"] = taxon
                row["gbif_status"] = "not_checked"
                row["gbif_occurrence_count"] = ""
                rows_out.append(row)
                continue

            match = resolve_name(taxon, name_cache)
            if match["matchType"] in ("NONE", None) or match["usageKey"] is None:
                row["resolved_taxon"] = taxon
                row["gbif_status"] = "name_unresolved"
                row["gbif_occurrence_count"] = ""
                rows_out.append(row)
                continue

            resolved = match["canonicalName"] or taxon
            count = occurrence_count(match["usageKey"], args.country, occ_cache)
            row["resolved_taxon"] = resolved
            row["gbif_status"] = "range_plausible" if count > 0 else "range_implausible"
            row["gbif_occurrence_count"] = count
            rows_out.append(row)

    save_cache(name_cache_path, name_cache)
    save_cache(occ_cache_path, occ_cache)

    fieldnames = ["otu", "rank", "taxon", "best_identity", "n_hits_in_margin",
                  "resolved_taxon", "gbif_status", "gbif_occurrence_count"]
    with open(args.out, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows_out)

    n_implausible = sum(1 for r in rows_out if r["gbif_status"] == "range_implausible")
    print(f"{len(rows_out)} OTUs checked, {n_implausible} flagged range_implausible -> {args.out}",
          file=sys.stderr)


if __name__ == "__main__":
    main()
