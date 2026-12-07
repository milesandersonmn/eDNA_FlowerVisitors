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
left as-is -- originally motivated by a real case (barcode_71,
"Eupithecia distinctaria" appearing to be a wrong, geographically
implausible congener). That original case turned out to be two separate
mistakes layered together, not range implausibility on its own: the
sample's country was wrongly recorded as Madagascar at the time (barcode_71
is actually Germany -- see samples.tsv), AND a separate lca.py rank_ceiling
bug (fixed) was letting sub-genus_identity hits reach species in the first
place -- with that fixed, this specific OTU now correctly resolves no
finer than genus and never reaches this code path at all. The demotion
logic below is still the right design for a genuinely range-implausible
species call when one occurs; just don't cite the original case as a
current example. Re-check ONE rank coarser (species
-> genus, using the genus GBIF's own match response already returned) and
report THAT if it passes; if the genus also fails, fall back to family
(not re-checked -- family-or-coarser is too broad for a country-occurrence
check to be informative, same reasoning CHECKED_RANKS already applies).
The original LCA rank/taxon are always kept alongside (`rank`/`taxon`,
untouched) so a demotion is visible, never a silent substitution.

Continent share (range_marginal): "> 0 in-country records" alone is too
lax. Real case: the mock community's Catocala aholibah, a North American
moth and a known-wrong call, has exactly 1 German GBIF record and passed.
A higher minimum count can't fix that without losing real taxa (barcode_71
Cephalops obtusinervis also has exactly 1 German record). What separates
them is the share of the taxon's global records in the sample's continent
(C. aholibah 0.1% in Europe, Cephalops 96%). Below --min-continent-share
the call is flagged range_marginal -- rank and taxon unchanged, a flag
only: a cosmopolitan species genuinely present in an under-recorded region
(Madagascar) can also have a tiny continent share. Threshold provisional.

A zero count at the FINAL reported rank is still a flag, not a rejection
-- GBIF coverage is uneven (Madagascar in particular is under-sampled
relative to Germany) -- surfaced for a human to look at rather than
silently dropped.

Caches name-resolution and occurrence-count lookups to disk
(--cache-dir) -- the same handful of taxa recur across many OTUs/barcodes.
"""
import argparse
import csv
import fcntl
import http.client
import json
import re
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

# http.client.RemoteDisconnected (a ConnectionError subclass) is NOT a
# urllib.error.URLError -- confirmed necessary on a real run: several
# gbif_plausibility jobs running concurrently (Snakemake, --cores 4) crashed
# uncaught on "Remote end closed connection without response" on the
# largest bins specifically, consistent with GBIF dropping connections under
# combined concurrent load from multiple processes each running their own
# independent, uncoordinated retry/rate-limit logic.
RETRYABLE = (urllib.error.URLError, urllib.error.HTTPError, TimeoutError,
             http.client.HTTPException, ConnectionError, OSError)

GBIF = "https://api.gbif.org/v1"
CHECKED_RANKS = {"species", "genus"}
GBIF_RANK = {"SPECIES": "species", "GENUS": "genus", "FAMILY": "family"}
RANK_LEVEL = {"family": 0, "genus": 1, "species": 2}
NEXT_COARSER = {"species": "genus", "genus": "family"}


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
        except RETRYABLE as e:
            last_err = e
            wait = 2 ** (attempt + 1)
            print(f"    request failed ({e}), retrying in {wait}s...", file=sys.stderr)
            time.sleep(wait)
    raise RuntimeError(f"giving up after {retries} attempts: {last_err}")


def load_cache(path):
    return json.loads(path.read_text()) if path.exists() else {}


def save_cache(path, cache):
    # Atomic write (temp file + rename) -- a concurrent reader either sees
    # the complete old file or the complete new one, never a truncated one
    # mid-write. Same fix applied to lca.py's sibling caches after a real
    # crash there (JSONDecodeError reading a cache another process was
    # mid-write on) -- fixing proactively here rather than waiting to hit
    # the same race, since the pattern is identical.
    tmp_path = path.with_suffix(path.suffix + ".tmp")
    tmp_path.write_text(json.dumps(cache))
    tmp_path.replace(path)


class CacheLock:
    """Exclusive lock spanning a cache file's full load-use-save cycle --
    see lca.py's CacheLock for the real crash this prevents. Held for both
    caches together here since gbif_check.py's classify() uses both the
    name and occurrence caches together per-row, not in separable phases
    the way lca.py's accession/taxid resolution is."""
    def __init__(self, cache_path):
        self.lock_path = Path(str(cache_path) + ".lock")

    def __enter__(self):
        self.fh = open(self.lock_path, "w")
        fcntl.flock(self.fh, fcntl.LOCK_EX)
        return self

    def __exit__(self, *exc_info):
        fcntl.flock(self.fh, fcntl.LOCK_UN)
        self.fh.close()


def resolve_name(name, cache):
    if name in cache:
        return cache[name]
    data = http_get_json(f"{GBIF}/species/match", {"name": name, "verbose": "false"})
    entry = {
        "usageKey": data.get("usageKey"),
        "canonicalName": data.get("canonicalName"),
        "matchType": data.get("matchType", "NONE"),
        "confidence": data.get("confidence", 0),
        "rank": data.get("rank"),  # GBIF's rank for the match itself -- see classify()
        "genus": data.get("genus"),
        "genusKey": data.get("genusKey"),
        "family": data.get("family"),
        "familyKey": data.get("familyKey"),
    }
    cache[name] = entry
    return entry


BINOMIAL = re.compile(r"^[A-Z][a-z]+ [a-z][a-z-]+$")


def is_binomial(name):
    """A plain 'Genus epithet' name -- not a BOLD/BIOUG placeholder, 'sp.',
    'cf.', subgenus-in-parentheses, or environmental-sample label."""
    return bool(name) and bool(BINOMIAL.match(name))


# GBIF statuses meaning "another name for that one accepted species".
# Pro-parte synonyms (split between several species), misapplied and
# doubtful names are deliberately left out.
SYNONYM_STATUSES = {"SYNONYM", "HOMOTYPIC_SYNONYM", "HETEROTYPIC_SYNONYM"}


def accepted_species(name, cache):
    """GBIF's accepted species name for binomial `name`, else `name` itself.

    NCBI can hold one species under two names with separate taxids, and
    the LCA of the two lineages is then the family however close the match
    (barcode_53: Meligethes planiusculus and its synonym Afrogethes
    planiusculus held 1.46M reads at family Nitidulidae). Only an exact,
    species-rank match within Insecta that GBIF marks as a synonym of a
    different species is mapped. Fuzzy or higher-rank matches, unknown
    names and the statuses left out above keep their own name. Cached per
    name, with GBIF's status kept for auditing; see plausible_synonym for
    the one check applied on top of GBIF."""
    if name not in cache:
        data = http_get_json(f"{GBIF}/species/match",
                             {"name": name, "class": "Insecta", "strict": "true",
                              "verbose": "false"})
        accepted = name
        if (data.get("matchType") == "EXACT" and data.get("rank") == "SPECIES"
                and data.get("canonicalName") == name and data.get("class") == "Insecta"
                and data.get("status") in SYNONYM_STATUSES
                and is_binomial(data.get("species"))):
            accepted = data["species"]
        cache[name] = {"accepted": accepted, "status": data.get("status"),
                       "matchType": data.get("matchType"), "usageKey": data.get("usageKey"),
                       "acceptedUsageKey": data.get("acceptedUsageKey")}
    accepted = cache[name]["accepted"]
    return accepted if accepted == name or plausible_synonym(name, accepted) else name


def plausible_synonym(name, accepted):
    """A synonym keeps its genus (species lumped within the genus) or its
    epithet (moved to another genus; gender endings may differ, e.g.
    Seladonia subaurata -> Halictus subauratus). GBIF's backbone also has
    mappings that change both at once, and some are plainly wrong
    (Brachycaudus helichrysi -> Hyalopterus pruni, two valid aphids, at
    99% match confidence), so those are not applied."""
    genus, epithet = name.split()
    acc_genus, acc_epithet = accepted.split()
    if genus == acc_genus:
        return True
    shared = 0
    for a, b in zip(epithet, acc_epithet):
        if a != b:
            break
        shared += 1
    return shared >= max(3, min(len(epithet), len(acc_epithet)) - 3)


def with_accepted_name(lineage, accepted_of):
    """`lineage` with species and genus replaced by the accepted name when
    its species is a binomial GBIF treats as a synonym (`accepted_of`:
    name -> accepted name). Family and above stay NCBI's: the LCA compares
    each rank on its own, so agreement at species is enough."""
    species = lineage.get("species")
    if not is_binomial(species):
        return lineage
    accepted = accepted_of(species)
    if accepted == species:
        return lineage
    return {**lineage, "species": accepted, "genus": accepted.split()[0]}


def occurrence_count(usage_key, country, cache):
    cache_key = f"{usage_key}:{country}"
    if cache_key in cache:
        return cache[cache_key]
    data = http_get_json(f"{GBIF}/occurrence/search",
                          {"taxonKey": usage_key, "country": country, "limit": 0})
    count = data.get("count", 0)
    cache[cache_key] = count
    return count


def scoped_count(usage_key, cache, **scope):
    """Occurrence count for a taxon under an arbitrary filter (continent=...,
    or none for the global total). Cached alongside the country counts."""
    cache_key = f"{usage_key}:" + ",".join(f"{k}={v}" for k, v in sorted(scope.items()))
    if cache_key in cache:
        return cache[cache_key]
    data = http_get_json(f"{GBIF}/occurrence/search",
                          {"taxonKey": usage_key, "limit": 0, **scope})
    cache[cache_key] = data.get("count", 0)
    return cache[cache_key]


def continent_share(usage_key, continent, occ_cache):
    """Fraction of a taxon's global GBIF records that fall in `continent`;
    None if the taxon has no records at all."""
    total = scoped_count(usage_key, occ_cache)
    if not total:
        return None
    return scoped_count(usage_key, occ_cache, continent=continent) / total


def classify(rank, taxon, country, name_cache, occ_cache):
    """Returns (reported_rank, resolved_taxon, gbif_status, gbif_occurrence_count,
    usage_key_checked) -- the last is the GBIF key the range check passed on
    (None if nothing passed), for the continent-share check in main()."""
    match = resolve_name(taxon, name_cache)
    if match["matchType"] in ("NONE", None) or match["usageKey"] is None:
        return rank, taxon, "name_unresolved", "", None

    # GBIF's own match can land at a rank COARSER than what we asked about
    # (matchType HIGHERRANK) -- confirmed on a real case: querying
    # "Cecidomyiidae sp." (a bare, genus-less placeholder) returns the FAMILY
    # Cecidomyiidae, not a species. Blindly trusting the input `rank` here
    # produced reported_rank="species" next to a family name -- a real bug,
    # not a hypothetical. Start the check from whichever is COARSER: what the
    # LCA call claimed, or what GBIF's match actually resolved to. (Never
    # the other direction -- an LCA call is also never pushed FINER than its
    # own rank just because the name happens to match a species record.)
    matched_rank = GBIF_RANK.get((match.get("rank") or "").upper())
    if matched_rank is None:
        # matched at order-or-coarser -- too broad to be a useful identification.
        return rank, taxon, "name_unresolved", "", None

    usage_key_by_rank = {"species": match["usageKey"], "genus": match["genusKey"],
                          "family": match["familyKey"]}
    name_by_rank = {"species": match["canonicalName"], "genus": match["genus"],
                     "family": match["family"]}

    # A real binomial that GBIF's backbone simply doesn't contain (matched only
    # to its genus) is a GBIF NAME gap, not range evidence -- the genetic call
    # stands. Confirmed on a real case: barcode_71 "Teucriogethes obscurus"
    # (100% identity, 10.7% gap to the nearest congener) came back
    # HIGHERRANK -> genus Teucriogethes and was reported demoted_to_genus, as
    # if the species were absent from Germany, when GBIF just didn't know the
    # name. Placeholders ("Cecidomyiidae sp. BOLD-...") are NOT binomials and
    # still go through the coarser-rank path below, which is correct for them.
    # Only the genus range is checkable here; if the genus itself has no
    # records in-country, fall through to the normal demotion path.
    if (rank == "species" and matched_rank == "genus" and is_binomial(taxon)
            and match.get("genus") == taxon.split()[0] and match.get("genusKey")):
        genus_count = occurrence_count(match["genusKey"], country, occ_cache)
        if genus_count > 0:
            return rank, taxon, "species_not_in_gbif", genus_count, match["genusKey"]

    current = matched_rank if RANK_LEVEL[matched_rank] < RANK_LEVEL[rank] else rank

    while current is not None:
        usage_key = usage_key_by_rank.get(current)
        if usage_key is None:
            current = NEXT_COARSER.get(current)
            continue
        if current == "family":
            # Family-or-coarser is too broad for a country-occurrence check to
            # be informative -- same reasoning CHECKED_RANKS applies elsewhere.
            status = "range_plausible" if current == rank else "demoted_to_family"
            return current, name_by_rank[current], status, "", None
        count = occurrence_count(usage_key, country, occ_cache)
        if count > 0:
            status = "range_plausible" if current == rank else f"demoted_to_{current}"
            return current, name_by_rank[current], status, count, usage_key
        current = NEXT_COARSER.get(current)

    return rank, taxon, "range_implausible", 0, None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--taxonomy-tsv", required=True,
                     help="lca.py output: otu, rank, taxon, best_identity, n_hits_in_margin")
    ap.add_argument("--country", required=True,
                     help="ISO 3166-1 alpha-2 code for the sample's collection site (DE, MG, ...)")
    ap.add_argument("--continent", default=None,
                     help="GBIF continent enum for the sample's country (EUROPE, AFRICA, ...); "
                          "enables the continent-share check")
    ap.add_argument("--min-continent-share", type=float, default=0.01,
                     help="flag range_marginal when less than this fraction of the "
                          "taxon's global records fall in --continent")
    ap.add_argument("--cache-dir", required=True, type=Path)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    args.cache_dir.mkdir(parents=True, exist_ok=True)
    name_cache_path = args.cache_dir / "name_resolution.json"
    occ_cache_path = args.cache_dir / "occurrence_counts.json"

    rows_out = []
    with CacheLock(name_cache_path), CacheLock(occ_cache_path):
        name_cache = load_cache(name_cache_path)
        occ_cache = load_cache(occ_cache_path)

        with open(args.taxonomy_tsv) as fh:
            reader = csv.DictReader(fh, delimiter="\t")
            in_fields = reader.fieldnames
            for row in reader:
                rank, taxon = row["rank"], row["taxon"]
                if rank not in CHECKED_RANKS or not taxon:
                    row["reported_rank"] = rank
                    row["resolved_taxon"] = taxon
                    row["gbif_status"] = "not_checked"
                    row["gbif_occurrence_count"] = ""
                    row["gbif_continent_share"] = ""
                    rows_out.append(row)
                    continue

                reported_rank, resolved_taxon, status, count, checked_key = classify(
                    rank, taxon, args.country, name_cache, occ_cache)
                share = ""
                if args.continent and checked_key is not None:
                    frac = continent_share(checked_key, args.continent, occ_cache)
                    if frac is not None:
                        share = f"{frac:.4f}"
                        if frac < args.min_continent_share:
                            # in-country records exist, but almost all of the
                            # taxon's records are elsewhere -- see module docstring
                            status = "range_marginal"
                row["reported_rank"] = reported_rank
                row["resolved_taxon"] = resolved_taxon
                row["gbif_status"] = status
                row["gbif_occurrence_count"] = count
                row["gbif_continent_share"] = share
                rows_out.append(row)

        save_cache(name_cache_path, name_cache)
        save_cache(occ_cache_path, occ_cache)

    # lca.py's columns pass through as they are (incl. name_notes)
    fieldnames = in_fields + ["reported_rank", "resolved_taxon", "gbif_status",
                              "gbif_occurrence_count", "gbif_continent_share"]
    with open(args.out, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows_out)

    n_demoted = sum(1 for r in rows_out if r["gbif_status"].startswith("demoted_"))
    n_implausible = sum(1 for r in rows_out if r["gbif_status"] == "range_implausible")
    n_marginal = sum(1 for r in rows_out if r["gbif_status"] == "range_marginal")
    print(f"{len(rows_out)} OTUs checked, {n_demoted} demoted (range-implausible at their "
          f"original rank, plausible one rank coarser), {n_implausible} still flagged "
          f"range_implausible with no plausible coarser rank, {n_marginal} range_marginal "
          f"(continent share < {args.min_continent_share}) -> {args.out}", file=sys.stderr)


if __name__ == "__main__":
    main()
