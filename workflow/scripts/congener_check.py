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

Deeper hit lists (--recheck). An OTU the standard 50-hit list leaves
untestable (no_congener_in_hits, hits_saturated_by_species,
hits_truncated_within_gap) is searched again by rule deep_blast with up to
taxonomy.deep_max_hits hits: megablast, like the standard search, and for
the no-congener and cut-off OTUs also dc-megablast, which reaches more
distant congeners (in the test below, 7 of 41 such OTUs found one only
that way). --recheck repeats this check on those lists, pooled per OTU,
for those OTUs only; every other row keeps its standard-list result. The
deep lists serve this check, never the LCA call: past the first 50 hits
more misidentified records tie with the true species (barcode_86: records
of three other hoverfly genera identical to Eristalis tenax), which
coarsens an LCA call but not a comparison within the genus. Test on
barcodes 71/53/79/86: 26 of 35 untestable species calls became testable
(docs/taxonomy_diagnostics.md).

Country fallback (--recheck with --country). An OTU still untestable after
the deep search gets no_congener_in_country when
  (1) GBIF records no other species of the call's genus in the country,
      under every genus the call has in NCBI or GBIF, and
  (2) no hit of another genus within --min-gap is recorded in the
      country, unnamed, or unknown to GBIF.
(1) is the argument behind close_congener_absent_from_country, made for
congeners the reference database lacks (barcodes 71/53/79/86: Malvapion
malvae, the only Malvapion species GBIF records in Germany; the nearest
sequenced species of any genus is 6-9% away). (2) stops the rule where a
close in-country relative sits in another genus, as after a genus split
(Pontoturania posterana: GBIF files it in Cochylis, and C. pallidana,
recorded in Germany, is 1.9% behind). Occurrences count at any number, so
a single in-country record of another species blocks the rule.

species_check values (flag only, never changes rank/taxon or filters):
  clear_gap                          gap >= --min-gap
  close_congener_absent_from_country gap small, but no close congener recorded in country
                                     and the hit list reaches past the gap
  no_congener_in_country             (--recheck only) untestable from the hits, but GBIF
                                     records no other species of the genus in the country
                                     and no in-country relative of another genus is within
                                     the gap -- see "Country fallback" above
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
                                     exist but were cut off by the hit-list length
  placeholder_name                   called "species" is a placeholder (BOLD BIN, "sp.")
  not_species                        OTU not reported at species rank

Per-OTU, not per-taxon: one taxon split across many OTUs/bins can mix
results (e.g. barcode_71 Eupithecia distinctaria: 6 OTUs clear_gap, 103
no_congener_in_hits). A per-taxon summary should take the most informative
OTU result, not the majority.

Hits are read the way lca.py reads them: records in --exclude-accessions
are dropped (they still count toward the truncation check above, since
BLAST returned them), and with --accepted-names every hit's species is
mapped to GBIF's accepted name first, so a synonym of the called species
counts as the species itself, not as a congener at a 0% gap.

Output columns: nearest_congener / nearest_congener_identity / congener_gap
describe the nearest congener (ties broken toward the most cautious, then
by name); close_congeners lists every congener within --min-gap with its
state (in / absent / unnamed / unverified / unknown). --recheck adds
congener_search (standard: checked on the standard list; deep: rechecked
on the deep lists) and genus_in_country (the country fallback's evidence:
the genera checked and how many other species GBIF records for them in
the country, plus any blocking relative of another genus).
"""
import argparse
import concurrent.futures
import contextlib
import csv
import gzip
import json
import sys
from collections import Counter, defaultdict, namedtuple
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
import gbif_check  # reuse resolve_name / occurrence_count / caches / is_binomial

# Calls the hit list could not test. rule deep_blast searches these OTUs
# again (untestable_otus.py selects them); the SENSITIVE ones also with
# dc-megablast, since what they lack is a more distant congener, not just
# more hits.
UNTESTABLE = ("no_congener_in_hits", "hits_saturated_by_species", "hits_truncated_within_gap")
SENSITIVE = ("no_congener_in_hits", "hits_truncated_within_gap")


def clean_acc(sseqid):
    return sseqid.split("|")[1] if "|" in sseqid else sseqid


def load_hits(blast_tsvs, min_query_coverage, excluded=frozenset()):
    """-> (coverage-filtered hits per query, pooled over all lists,
           per query: (distinct subjects returned, identity of the weakest
           one) for each list that holds the query).

    A subject's identity is its best HSP's: BLAST ranks subjects by their
    best HSP, so a weak secondary HSP says nothing about where the list
    was cut off. Excluded subjects still count there: BLAST returned them.
    Lists may be gzipped (rule deep_blast's are)."""
    hits = defaultdict(list)
    returned = defaultdict(list)
    for path in blast_tsvs:
        subject_best = defaultdict(dict)
        opener = gzip.open if str(path).endswith(".gz") else open
        with opener(path, "rt") as fh:
            for line in fh:
                if not line.strip():
                    continue
                q, s, pid, cov = line.rstrip("\n").split("\t")
                subject_best[q][s] = max(subject_best[q].get(s, 0.0), float(pid))
                if clean_acc(s) in excluded:
                    continue
                if float(cov) / 100.0 >= min_query_coverage:
                    hits[q].append((clean_acc(s), float(pid)))
        for q, best in subject_best.items():
            returned[q].append((len(best), min(best.values())))
    return hits, returned


Comparison = namedtuple("Comparison", "self_best congeners others genera all_self")


def congeners_by_identity(taxon, hits, acc2taxid, taxid2lineage, accepted_of=None):
    """-> Comparison: best identity to the called species (None if no hit is
    it), {congener species: best pid}, {other named species: best pid} (of
    another genus or of none), the call's genera, and whether every hit is
    the called species.

    A hit is the called species if its NCBI or accepted species is the
    call. It is a congener if it is another species whose genus, under
    either name, is a genus of the call (the call's own, or NCBI's or
    GBIF's for the call's own records): GBIF and NCBI sometimes put close
    species in different genera (Maculinea arion vs Phengaris teleius), and
    a congener missed that way would make the call look robust. Without
    accepted names this is the plain same-genus test."""
    rows = []
    for acc, pid in hits:
        ncbi = taxid2lineage.get(str(acc2taxid.get(acc)), {})
        named = gbif_check.with_accepted_name(ncbi, accepted_of) if accepted_of else ncbi
        rows.append((ncbi, named, pid, taxon in (ncbi.get("species"), named.get("species"))))
    self_best = max((pid for _, _, pid, is_self in rows if is_self), default=None)
    genera = {taxon.split()[0]} | {lin.get("genus") for ncbi, named, _, is_self in rows
                                   if is_self for lin in (ncbi, named)}
    genera.discard(None)
    congeners, others = {}, {}
    for ncbi, named, pid, is_self in rows:
        sp = named.get("species")
        if is_self or not sp:
            continue
        group = (congeners if ncbi.get("genus") in genera or named.get("genus") in genera
                 else others)
        group[sp] = max(group.get(sp, pid), pid)
    return Comparison(self_best, congeners, others, genera,
                      bool(rows) and all(r[3] for r in rows))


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


def cut_off_within_gap(lists, max_hits, self_best, min_gap_pct):
    """Every hit list holding the OTU returned the full max_hits subjects
    and ends inside the gap, so congeners inside it may have been cut off.
    One list reaching past the gap is enough to see them."""
    return bool(lists) and all(n >= max_hits and self_best - lowest < min_gap_pct
                               for n, lowest in lists)


def check_call(taxon, comp, lists, max_hits, min_gap_pct, country, name_cache, occ_cache):
    """-> (nearest congener, its identity, gap, close congeners, species_check)
    for one species call; `lists` as load_hits returns them per query."""
    if not gbif_check.is_binomial(taxon):
        # "Thysanoptera sp. A_138" etc. -- no genus to compare within
        return "", "", "", "", "placeholder_name"
    if not comp.congeners and comp.all_self:
        # every hit is the called species: congeners may exist in the DB
        # but were cut off by the hit-list length
        return "", "", "", "", "hits_saturated_by_species"
    if not comp.congeners or comp.self_best is None:
        return "", "", "", "", "no_congener_in_hits"
    close = {c: p for c, p in comp.congeners.items() if comp.self_best - p < min_gap_pct}
    states = {c: congener_state(c, country, name_cache, occ_cache) for c in close}
    if close:
        check = CHECK_FOR_STATE[min(states.values(), key=CAUTION.get)]
        name, pid = min(close.items(), key=lambda kv: (-kv[1], CAUTION[states[kv[0]]], kv[0]))
        if (check == "close_congener_absent_from_country"
                and cut_off_within_gap(lists, max_hits, comp.self_best, min_gap_pct)):
            # list cut off inside the gap: an in-country congener may sit
            # just below the last hit returned
            check = "hits_truncated_within_gap"
    else:
        check = "clear_gap"
        name, pid = min(comp.congeners.items(), key=lambda kv: (-kv[1], kv[0]))
    close_list = "; ".join(f"{c} {p:.2f} {states[c]}"
                           for c, p in sorted(close.items(), key=lambda kv: (-kv[1], kv[0])))
    return name, f"{pid:.2f}", f"{comp.self_best - pid:.2f}", close_list, check


def gbif_match(rank, name, cache):
    """GBIF backbone match for an Insecta species or genus name, exact
    matches only -> keys of the ACCEPTED taxon ({speciesKey, genusKey,
    genus}; a synonym genus such as Pontoturania gives Cochylis), all None
    when the name does not match exactly."""
    key = f"{rank}:{name}"
    if key not in cache:
        data = gbif_check.http_get_json(
            f"{gbif_check.GBIF}/species/match",
            {"name": name, "rank": rank.upper(), "class": "Insecta", "strict": "true",
             "verbose": "false"})
        exact = (data.get("matchType") == "EXACT" and data.get("rank") == rank.upper()
                 and data.get("canonicalName") == name)
        cache[key] = {k: data.get(k) if exact else None
                      for k in ("speciesKey", "genusKey", "genus")}
        cache[key]["status"] = data.get("status")
    return cache[key]


def species_in_country(genus_key, country, cache):
    """{GBIF speciesKey: records} for each species of a genus with records
    in the country (occurrences are filed under accepted species)."""
    key = f"{genus_key}:{country}"
    if key not in cache:
        data = gbif_check.http_get_json(
            f"{gbif_check.GBIF}/occurrence/search",
            {"genusKey": genus_key, "country": country, "facet": "speciesKey",
             "facetLimit": 1000, "limit": 0})
        counts = data["facets"][0]["counts"] if data.get("facets") else []
        cache[key] = {c["name"]: c["count"] for c in counts}
    return cache[key]


def country_fallback(taxon, comp, country, min_gap_pct, name_cache, occ_cache, genus_cache):
    """-> ("no_congener_in_country", or None to keep the untestable label;
    the evidence, for the genus_in_country column). See the module
    docstring ("Country fallback")."""
    if comp.self_best is None:
        return None, "no hit of the called species"
    sp = gbif_match("species", taxon, genus_cache)
    if sp["speciesKey"] is None or sp["genusKey"] is None:
        return None, f"{taxon} not matched in GBIF"
    genus_keys = {sp["genusKey"]: sp["genus"]}
    for g in sorted(comp.genera):
        m = gbif_match("genus", g, genus_cache)
        if m["genusKey"] is None:
            return None, f"genus {g} not matched in GBIF"
        genus_keys[m["genusKey"]] = m["genus"]
    own = str(sp["speciesKey"])
    others = {k for gk in genus_keys for k in species_in_country(gk, country, genus_cache)
              if k != own}
    where = f"{', '.join(sorted(set(genus_keys.values())))} in {country}"
    if others:
        return None, f"{where}: {len(others)} other species recorded"
    note = f"{where}: no other species recorded"
    near = {s: p for s, p in comp.others.items() if comp.self_best - p < min_gap_pct}
    states = {s: congener_state(s, country, name_cache, occ_cache) for s in near}
    blocking = sorted((s for s in near if states[s] != "absent"), key=lambda s: (-near[s], s))
    if blocking:
        return None, note + "; other genera within the gap: " + "; ".join(
            f"{s} {near[s]:.2f} {states[s]}" for s in blocking)
    return "no_congener_in_country", note


def lineage_caches(cache_dir, accessions, email, api_key, workers):
    """lca.py's accession -> taxid -> lineage caches. With `email`, the
    accessions not in them yet are first resolved against NCBI exactly as
    lca.py does (the deep lists reach records no lca_assign run has seen);
    without it they stay unresolved and their hits are skipped."""
    acc_path = cache_dir / "accession2taxid.json"
    lin_path = cache_dir / "taxid2lineage.json"
    if not email:
        return json.loads(acc_path.read_text()), json.loads(lin_path.read_text())
    import lca  # only needed here; lca.py imports gbif_check itself
    limiter = lca.RateLimiter(0.11 if api_key else 0.4)
    tool = "eDNA_FlowerVisitors_congener"
    with lca.CacheLock(acc_path):
        acc2taxid = lca.load_cache(acc_path)
        n_before = len(acc2taxid)
        lca.resolve_taxids(sorted(accessions), acc2taxid, email, tool, api_key, limiter, workers)
        if len(acc2taxid) > n_before:
            lca.save_cache(acc_path, acc2taxid)
    taxids = sorted({str(acc2taxid[a]) for a in accessions if a in acc2taxid})
    with lca.CacheLock(lin_path):
        taxid2lineage = lca.load_cache(lin_path)
        n_before = len(taxid2lineage)
        lca.resolve_lineages(taxids, taxid2lineage, email, tool, api_key, limiter, workers)
        if len(taxid2lineage) > n_before:
            lca.save_cache(lin_path, taxid2lineage)
    print(f"lineages: {len(accessions)} accessions, "
          f"{sum(1 for a in accessions if a not in acc2taxid)} unresolved", file=sys.stderr)
    return acc2taxid, taxid2lineage


def prefetch_accepted(names, cache_path, workers, save_every=500):
    """The accepted-name cache, with every name in `names` looked up first,
    `workers` lookups at a time (a deep hit list holds thousands of
    species; one by one that took about an hour per 8,000 names).

    One job fetches at a time (a separate fetch lock), so concurrent jobs
    neither repeat each other's lookups nor multiply the load on GBIF, and
    progress is merged into the shared cache every `save_every` names, so an
    interrupted job keeps what it fetched. The cache's own lock is held
    only for those merges: lca_assign jobs use it too."""
    with gbif_check.CacheLock(Path(str(cache_path) + ".fetch")):
        cache = gbif_check.load_cache(cache_path)
        missing = sorted(set(names) - set(cache))
        if not missing:
            return cache
        print(f"GBIF accepted names: looking up {len(missing)}", file=sys.stderr)
        fetched = {}

        def fetch(name):
            entry = {}
            gbif_check.accepted_species(name, entry)
            return name, entry[name]

        def merge():
            with gbif_check.CacheLock(cache_path):
                merged = gbif_check.load_cache(cache_path)
                merged.update(fetched)
                gbif_check.save_cache(cache_path, merged)
            return merged

        pool = concurrent.futures.ThreadPoolExecutor(max_workers=workers)
        try:
            for i, (name, entry) in enumerate(pool.map(fetch, missing), 1):
                fetched[name] = entry
                if i % save_every == 0:
                    merge()
                    print(f"    {i}/{len(missing)}", file=sys.stderr)
        except BaseException:
            pool.shutdown(wait=True, cancel_futures=True)
            merge()
            raise
        pool.shutdown()
        return merge()


def is_species_call(row):
    return ((row.get("reported_rank") or row["rank"]) == "species"
            and row["rank"] == "species" and bool(row["taxon"]))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--blast-tsv", required=True, nargs="+",
                    help="hit list(s) for the OTUs, pooled per OTU when several "
                         "(--recheck: the deep megablast and dc-megablast lists); "
                         "gzipped is fine")
    ap.add_argument("--taxonomy", required=True,
                    help="gbif_plausibility (or lca_assign) output TSV; with --recheck, "
                         "this script's own standard-list output")
    ap.add_argument("--recheck", action="store_true",
                    help="check again, on --blast-tsv, only the OTUs --taxonomy left "
                         "untestable (with --country, then the country fallback); keep "
                         "every other row; add congener_search and genus_in_country")
    ap.add_argument("--lineage-cache-dir", required=True, type=Path,
                    help="lca.py's cache dir (accession2taxid.json, taxid2lineage.json)")
    ap.add_argument("--email", default=None,
                    help="NCBI contact: with it, accessions missing from the lineage "
                         "cache are resolved first, as lca.py does")
    ap.add_argument("--api-key", default=None)
    ap.add_argument("--ncbi-workers", type=int, default=4)
    ap.add_argument("--gbif-cache-dir", required=True, type=Path)
    ap.add_argument("--gbif-workers", type=int, default=4,
                    help="GBIF accepted-name lookups in flight at once")
    ap.add_argument("--country", default=None,
                    help="ISO alpha-2; omit when the sample has no collection site")
    ap.add_argument("--min-query-coverage", type=float, required=True)
    ap.add_argument("--min-gap", type=float, required=True,
                    help="identity gap (fraction, e.g. 0.03) counted as clearly separated")
    ap.add_argument("--max-hits", type=int, required=True,
                    help="-max_target_seqs the BLAST step used (taxonomy.max_hits_per_query; "
                         "taxonomy.deep_max_hits with --recheck)")
    ap.add_argument("--exclude-accessions", default="",
                    help="comma-separated reference accessions left out of the comparison "
                         "(config taxonomy.exclude_accessions)")
    ap.add_argument("--accepted-names", action="store_true",
                    help="map hit species to GBIF's accepted names, as lca.py does")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    excluded = {a for a in args.exclude_accessions.split(",") if a}
    hits, returned = load_hits(args.blast_tsv, args.min_query_coverage, excluded)
    min_gap_pct = args.min_gap * 100.0

    with open(args.taxonomy) as f:
        reader = csv.DictReader(f, delimiter="\t")
        rows = list(reader)
        fieldnames = list(reader.fieldnames)
    if args.recheck:
        fieldnames += ["congener_search", "genus_in_country"]
        todo = [r for r in rows if r["species_check"] in UNTESTABLE]
        unsearched = [r["otu"] for r in todo if r["otu"] not in returned]
        if unsearched:
            raise SystemExit(f"{len(unsearched)} untestable OTUs are in none of "
                             f"{args.blast_tsv} (e.g. {unsearched[0]}): were they searched?")
    else:
        fieldnames += ["nearest_congener", "nearest_congener_identity", "congener_gap",
                       "close_congeners", "species_check"]
        todo = [r for r in rows if is_species_call(r)]
    compared = [r for r in todo if gbif_check.is_binomial(r["taxon"])]

    accessions = {acc for r in compared for acc, _ in hits.get(r["otu"], [])}
    acc2taxid, taxid2lineage = lineage_caches(args.lineage_cache_dir, accessions, args.email,
                                              args.api_key, args.ncbi_workers)

    args.gbif_cache_dir.mkdir(parents=True, exist_ok=True)
    name_cache_path = args.gbif_cache_dir / "name_resolution.json"
    occ_cache_path = args.gbif_cache_dir / "occurrence_counts.json"
    accepted_cache_path = args.gbif_cache_dir / "accepted_names.json"
    genus_cache_path = args.gbif_cache_dir / "genus_species.json"

    # Accepted names are all looked up before the per-OTU loop (which then
    # reads them from the cache), so the two caches locked below are not
    # held while thousands of names are fetched.
    accepted_cache = {}
    if args.accepted_names:
        names = set()  # what congeners_by_identity asks for: the hits' NCBI species
        for r in compared:
            for acc, _ in hits.get(r["otu"], []):
                sp = taxid2lineage.get(str(acc2taxid.get(acc)), {}).get("species")
                if gbif_check.is_binomial(sp):
                    names.add(sp)
        accepted_cache = prefetch_accepted(names, accepted_cache_path, args.gbif_workers)
    n_accepted_cached = len(accepted_cache)
    accepted_of = ((lambda n: gbif_check.accepted_species(n, accepted_cache))
                   if args.accepted_names else None)

    fallback = bool(args.recheck and args.country)
    counts = Counter()
    moves = Counter()
    with contextlib.ExitStack() as locks:
        for path in [name_cache_path, occ_cache_path] + ([genus_cache_path] if fallback else []):
            locks.enter_context(gbif_check.CacheLock(path))
        name_cache = gbif_check.load_cache(name_cache_path)
        occ_cache = gbif_check.load_cache(occ_cache_path)
        genus_cache = gbif_check.load_cache(genus_cache_path) if fallback else {}

        for row in rows:
            if args.recheck:
                rechecked = row["species_check"] in UNTESTABLE
                row["congener_search"] = "deep" if rechecked else "standard"
                row["genus_in_country"] = ""
                if not rechecked:
                    counts[row["species_check"]] += 1
                    continue
            elif not is_species_call(row):
                row.update(nearest_congener="", nearest_congener_identity="", congener_gap="",
                           close_congeners="", species_check="not_species")
                counts["not_species"] += 1
                continue
            taxon = row["taxon"]
            comp = (congeners_by_identity(taxon, hits.get(row["otu"], []), acc2taxid,
                                          taxid2lineage, accepted_of)
                    if gbif_check.is_binomial(taxon) else None)
            cong, cong_pid, gap, close_list, check = check_call(
                taxon, comp, returned.get(row["otu"], []), args.max_hits, min_gap_pct,
                args.country, name_cache, occ_cache)
            if fallback and check in UNTESTABLE:
                label, row["genus_in_country"] = country_fallback(
                    taxon, comp, args.country, min_gap_pct, name_cache, occ_cache, genus_cache)
                check = label or check
            if args.recheck:
                moves[(row["species_check"], check)] += 1
            row.update(nearest_congener=cong, nearest_congener_identity=cong_pid,
                       congener_gap=gap, close_congeners=close_list, species_check=check)
            counts[check] += 1

        gbif_check.save_cache(name_cache_path, name_cache)
        gbif_check.save_cache(occ_cache_path, occ_cache)
        if fallback:
            gbif_check.save_cache(genus_cache_path, genus_cache)

    if len(accepted_cache) > n_accepted_cached:
        with gbif_check.CacheLock(accepted_cache_path):
            merged = gbif_check.load_cache(accepted_cache_path)
            merged.update(accepted_cache)
            gbif_check.save_cache(accepted_cache_path, merged)

    with open(args.out, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)

    summary = ", ".join(f"{k}={v}" for k, v in sorted(counts.items()) if k != "not_species")
    print(f"{len(rows)} OTUs; species-rank checks: {summary or 'none'} -> {args.out}",
          file=sys.stderr)
    for (old, new), n in sorted(moves.items(), key=lambda kv: -kv[1]):
        print(f"    rechecked: {old} -> {new}: {n}", file=sys.stderr)


if __name__ == "__main__":
    main()
