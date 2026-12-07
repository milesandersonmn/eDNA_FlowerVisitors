#!/usr/bin/env python3
"""Lowest-common-ancestor assignment from BLAST output.

Take the set of hits within `lca_margin` of the best pairwise identity and
assign the OTU to the lowest rank they all share. Fixes top-hit artefacts
(e.g. alphabetical ties) and forces genus/family calls on shared barcodes.

Two independent mechanisms combine to produce the final call:
- LCA agreement: the deepest rank at which every within-margin hit shares
  the same name. This is what resolves ties/near-ties among close hits.
- Identity ceiling: best-hit identity caps how fine a rank can EVER be
  claimed (>= species_identity -> species possible, >= genus_identity ->
  genus possible, >= family_identity -> family possible, otherwise
  order-or-coarser only), independent of how
  well the within-margin hits agree with each other. A single ~95%-identity
  best hit shouldn't be called to species just because nothing else beat it.
The final rank is whichever of the two is COARSER -- neither mechanism can
push the call to a finer resolution than the other allows.

Query coverage is checked per hit (config taxonomy.min_query_coverage,
matching the project's established dedup/-aL coverage-blindness lesson --
see docs/cluster_polish_diagnostics.md and cross_bin_dedup.py): a short
partial alignment that happens to be high-identity over its own short span
must not be allowed to anchor a species-level call. Hits between
min_partial_coverage and min_query_coverage can't anchor a call either,
but they do join the LCA set when they are clearly closer (by more than
the margin) than the best full-coverage hit, so a contradicting partial
hit coarsens the call instead of being silently ignored (see main()).

Two reference-naming problems are handled before the LCA, since one
inconsistent record among the within-margin hits otherwise pushes the
call up the tree however close the match:
- Synonyms (--accepted-names): species names are mapped to GBIF's
  accepted names (gbif_check.accepted_species), so one species filed in
  NCBI under two names counts as one (barcode_53: Meligethes / Afrogethes
  planiusculus, 1.46M reads held at family). Only for OTUs whose identity
  ceiling allows genus or species: below that, names can't change the call.
  Accepted names may merge but never split: GBIF and NCBI sometimes place
  close species in different genera (GBIF: Maculinea arion but Phengaris
  teleius, both Phengaris in NCBI), so the call under NCBI's own names is
  kept when it is the finer one.
- Misidentified records (--exclude-accessions, config
  taxonomy.exclude_accessions) are dropped from every hit list
  (barcode_86: an "Empis sp." voucher matching as closely as 49 Eristalis
  tenax records held 321k reads at order Diptera).
Both are listed per OTU in the name_notes column.

Taxonomy per hit is resolved ON DEMAND (accession -> taxid -> lineage via
NCBI E-utilities), not baked into the reference DB build -- the set of
accessions that actually win as BLAST hits across all OTUs/barcodes is
tiny relative to the several-million-record reference DB, so resolving it
here keeps the DB-build fetch lean and avoids fetching taxonomy for
reference sequences that never get hit. Results are cached to disk
(--cache-dir, two flat JSON files) so repeated runs across many OTUs and
barcodes don't re-query the same accession or taxid twice.
"""
import argparse
import concurrent.futures
import fcntl
import http.client
import json
import re
import sys
import threading
import time
import urllib.error
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
import gbif_check  # accepted_species / with_accepted_name, and its cache helpers

# http.client.RemoteDisconnected (a ConnectionError subclass) is NOT a
# urllib.error.URLError -- confirmed necessary on a real run of the sibling
# gbif_check.py, same http pattern: concurrent processes hitting a service
# simultaneously can get a connection dropped rather than a clean HTTP
# error, and that wasn't being retried.
RETRYABLE = (urllib.error.URLError, urllib.error.HTTPError, TimeoutError,
             http.client.HTTPException, ConnectionError, OSError)

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
RANKS = ["superkingdom", "kingdom", "phylum", "class", "order", "family", "genus", "species"]
RANK_ORDER = {r: i for i, r in enumerate(RANKS)}


class RateLimiter:
    """Shared across worker threads -- caps the aggregate request-issue rate,
    not a per-thread rate, so concurrency can't multiply our load on NCBI.
    Same pattern already validated in resources/build_reference_db.py
    (~4x measured speedup at 4 workers, still safely under NCBI's
    unauthenticated 3 req/sec cap -- the bottleneck there was per-request
    latency, not our own throttling, which is exactly what concurrent
    in-flight requests fixes)."""

    def __init__(self, min_interval):
        self.min_interval = min_interval
        self.lock = threading.Lock()
        self.last = 0.0

    def wait(self):
        with self.lock:
            now = time.monotonic()
            sleep_for = self.last + self.min_interval - now
            if sleep_for > 0:
                time.sleep(sleep_for)
            self.last = time.monotonic()


def http_post(url, params, retries=5):
    """POST, not GET -- confirmed necessary on a real run: esummary with 200
    batched accessions in the query string hit NCBI's own URL-length limit
    (HTTP 414) well under what a plain byte-count estimate would suggest is
    safe. NCBI's own E-utilities docs recommend POST for exactly this batch
    size; GET was fine for esearch/efetch's much shorter id lists but not
    for the wide accession/taxid batches lca.py resolves."""
    data = urllib.parse.urlencode(params).encode()
    last_err = None
    for attempt in range(retries):
        try:
            with urllib.request.urlopen(url, data=data, timeout=60) as resp:
                return resp.read()
        except RETRYABLE as e:
            last_err = e
            wait = 2 ** (attempt + 1)
            print(f"    request failed ({e}), retrying in {wait}s...", file=sys.stderr)
            time.sleep(wait)
    raise RuntimeError(f"giving up after {retries} attempts: {last_err}")


def load_cache(path):
    return json.loads(path.read_text()) if path.exists() else {}


def save_cache(path, cache):
    # Atomic write (temp file + rename, which POSIX guarantees is atomic) --
    # a concurrent reader either sees the complete old file or the complete
    # new one, never a truncated one mid-write.
    tmp_path = path.with_suffix(path.suffix + ".tmp")
    tmp_path.write_text(json.dumps(cache))
    tmp_path.replace(path)


class CacheLock:
    """Exclusive lock spanning one cache file's full load-resolve-save cycle.

    Confirmed necessary on a real run: multiple lca_assign jobs for the mock
    community (small, fast, enough overlap under --cores 6 to actually
    race) hit the shared taxonomy cache concurrently. Atomic writes alone
    stop a reader from ever seeing a truncated file (that was the crash:
    JSONDecodeError on an empty read), but two writers could still race to
    read-modify-write and silently drop each other's newly-resolved
    entries. This serializes the whole cycle per cache file instead --
    cheap, since these jobs are already bottlenecked on the NCBI rate
    limit, not on compute, so waiting for another job's cache turn costs
    little beyond what the rate limit already enforces.
    """
    def __init__(self, cache_path):
        self.lock_path = Path(str(cache_path) + ".lock")

    def __enter__(self):
        self.fh = open(self.lock_path, "w")
        fcntl.flock(self.fh, fcntl.LOCK_EX)
        return self

    def __exit__(self, *exc_info):
        fcntl.flock(self.fh, fcntl.LOCK_UN)
        self.fh.close()


def _fetch_taxid_batch(batch, email, tool, api_key, limiter):
    params = {"db": "nuccore", "id": ",".join(batch), "retmode": "json",
              "email": email, "tool": tool}
    if api_key:
        params["api_key"] = api_key
    limiter.wait()
    data = json.loads(http_post(f"{EUTILS}/esummary.fcgi", params))
    result = data.get("result", {})
    if len(result.get("uids", [])) < len(batch):
        print(f"    WARNING: requested {len(batch)} accessions, got "
              f"{len(result.get('uids', []))} back.", file=sys.stderr)
    out = {}
    for uid in result.get("uids", []):
        doc = result[uid]
        acc = doc.get("accessionversion") or doc.get("caption")
        taxid = doc.get("taxid")
        if acc and taxid:
            out[acc] = taxid
    return out


def resolve_taxids(accessions, cache, email, tool, api_key, limiter, workers):
    """accession.version -> taxid, via esummary, batched, cached, concurrent."""
    missing = [a for a in accessions if a not in cache]
    batches = [missing[i:i + 200] for i in range(0, len(missing), 200)]
    with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as ex:
        futures = [ex.submit(_fetch_taxid_batch, b, email, tool, api_key, limiter)
                   for b in batches]
        for f in concurrent.futures.as_completed(futures):
            cache.update(f.result())
    return cache


def _fetch_lineage_batch(batch, email, tool, api_key, limiter):
    params = {"db": "taxonomy", "id": ",".join(batch), "retmode": "xml",
              "email": email, "tool": tool}
    if api_key:
        params["api_key"] = api_key
    limiter.wait()
    xml_bytes = http_post(f"{EUTILS}/efetch.fcgi", params)
    root = ET.fromstring(xml_bytes)
    taxa = root.findall("Taxon")
    if len(taxa) < len(batch):
        # Confirmed necessary on a real run: a batch can come back
        # syntactically valid (no exception) but semantically empty or
        # partial with no HTTP-level error -- silently continuing here
        # previously produced a 100%-empty cache with a "successful" exit.
        print(f"    WARNING: requested {len(batch)} taxids, got {len(taxa)} back. "
              f"First 500 bytes of response: {xml_bytes[:500]!r}", file=sys.stderr)
    out = {}
    for taxon in taxa:
        tid = taxon.findtext("TaxId")
        lineage = {}
        own_rank = taxon.findtext("Rank")
        own_name = taxon.findtext("ScientificName")
        if own_rank in RANKS:
            lineage[own_rank] = own_name
        for lt in taxon.findall("./LineageEx/Taxon"):
            rank = lt.findtext("Rank")
            name = lt.findtext("ScientificName")
            if rank in RANKS:
                lineage[rank] = name
        out[tid] = lineage
    return out


def resolve_lineages(taxids, cache, email, tool, api_key, limiter, workers):
    """taxid -> {rank: name}, via efetch taxonomy XML, batched, cached, concurrent."""
    missing = [str(t) for t in taxids if str(t) not in cache]
    batches = [missing[i:i + 200] for i in range(0, len(missing), 200)]
    with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as ex:
        futures = [ex.submit(_fetch_lineage_batch, b, email, tool, api_key, limiter)
                   for b in batches]
        for f in concurrent.futures.as_completed(futures):
            cache.update(f.result())
    return cache


def lca_of(lineages):
    """Deepest rank at which every lineage in the list agrees on a name."""
    for rank in reversed(RANKS):
        names = {lin.get(rank) for lin in lineages}
        if len(names) == 1 and None not in names:
            return rank, names.pop()
    return None, None


def shared_name_at_or_above(lineages, rank):
    """Deepest rank at or above `rank` where every lineage has the same name.

    The identity ceiling can cap a call at a rank the references never
    name: placeholder species ("Cecidomyiidae sp. BIOUG32051-C01") carry a
    species and a family but no genus -- 38% of cached lineages. Reading
    the capped rank straight off the first lineage gave "genus" with a
    blank name (barcode_71: 128k reads, 11%, almost all high-confidence,
    silently dropped by taxon_summary). Step up to the nearest rank that
    is named instead -- here, the family.
    """
    for r in reversed(RANKS[:RANK_ORDER[rank] + 1]):
        names = {lin.get(r) for lin in lineages}
        if len(names) == 1 and None not in names:
            return r, names.pop()
    return None, None


def call_at(lineages, ceiling):
    """(rank, name) the lineages support under the identity ceiling: the
    LCA, coarsened to the ceiling, named at the deepest shared rank at or
    above that. (None, None) without any shared rank."""
    lca_rank, _ = lca_of(lineages)
    if lca_rank is None:
        return None, None
    return shared_name_at_or_above(lineages, coarser(lca_rank, ceiling))


def rank_ceiling(best_identity, species_identity, genus_identity, family_identity):
    if best_identity >= species_identity:
        return "species"
    if best_identity >= genus_identity:
        return "genus"
    if best_identity < family_identity:
        # Below family_identity even a family name is unreliable: on the mock
        # community, family calls under ~84% identity were right at most 2 in
        # 3 times (>= 96% right from 90%). Cap at order instead.
        return "order"
    # Below even genus_identity: family-or-coarser only (per module docstring).
    # NOT None -- coarser() treats None as "unrestricted," which silently let
    # low-identity hits through at whatever rank the margin happened to agree
    # on (confirmed on real data: 253/616 sub-genus-identity OTUs in the mock
    # community alone were still being called all the way to species, down to
    # 78.6% identity). "family" is a real RANK_ORDER entry, so coarser()
    # correctly caps instead of waiving the restriction.
    return "family"


_SSEQID_RE = re.compile(r"^[a-z]{2,4}\|([^|]+)\|?$")


def clean_sseqid(sseqid):
    """BLAST's -parse_seqids wraps recognized-format accessions as
    'dbj|AB002173.1|' / 'gb|MK123456.1|' / 'emb|...|' in its own -outfmt
    output -- confirmed directly on real blast.tsv output, consistently
    across all three INSD source-db prefixes actually present. NCBI's
    esummary tolerates being QUERIED with that wrapped form (silently
    parses out the real accession), but its response reports the clean
    accession.version back -- so caching under the wrapped query string
    would leave every later lookup by the same wrapped sseqid unable to
    find its own cached entry. Strip the wrapper before it's ever used as
    a key, on both the query side and the lookup side, so they agree."""
    m = _SSEQID_RE.match(sseqid)
    return m.group(1) if m else sseqid


def coarser(rank_a, rank_b):
    """Whichever rank is coarser (earlier in RANKS); None means unrestricted."""
    if rank_a is None:
        return rank_b
    if rank_b is None:
        return rank_a
    return rank_a if RANK_ORDER[rank_a] <= RANK_ORDER[rank_b] else rank_b


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--blast-tsv", required=True,
                     help="blastn -outfmt '6 qseqid sseqid pident qcovhsp'")
    ap.add_argument("--lca-margin", type=float, required=True)
    ap.add_argument("--species-identity", type=float, required=True)
    ap.add_argument("--genus-identity", type=float, required=True)
    # Defaults mirror config/config.yaml (taxonomy.family_identity /
    # taxonomy.min_partial_coverage); rule lca_assign always passes the
    # config values explicitly.
    ap.add_argument("--family-identity", type=float, default=0.85,
                     help="below this best-hit identity the call is capped at order")
    ap.add_argument("--min-query-coverage", type=float, required=True)
    ap.add_argument("--min-partial-coverage", type=float, default=0.50,
                     help="hits below --min-query-coverage but at or above this can't "
                          "anchor a call, but still join the LCA set when their "
                          "identity beats the best full-coverage hit by more than the margin")
    ap.add_argument("--exclude-accessions", default="",
                     help="comma-separated reference accessions dropped from every hit "
                          "list (config taxonomy.exclude_accessions)")
    ap.add_argument("--accepted-names", action="store_true",
                     help="map species names to GBIF's accepted names before the LCA")
    ap.add_argument("--gbif-cache-dir", type=Path, default=None,
                     help="gbif_check's cache dir (accepted_names.json); "
                          "required with --accepted-names")
    ap.add_argument("--cache-dir", required=True, type=Path)
    ap.add_argument("--email", required=True)
    ap.add_argument("--tool", default="eDNA_FlowerVisitors_lca")
    ap.add_argument("--api-key", default=None)
    ap.add_argument("--min-interval", type=float, default=None,
                     help="minimum seconds between request ISSUES, shared across "
                          "all workers; default 0.4 without an API key (NCBI's 3 "
                          "req/sec limit), 0.11 with one")
    ap.add_argument("--workers", type=int, default=4,
                     help="concurrent NCBI requests in flight (default 4 -- "
                          "measured as ~4x serial throughput on the reference-DB "
                          "fetch while staying well under NCBI's cap)")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    if args.accepted_names and args.gbif_cache_dir is None:
        ap.error("--accepted-names needs --gbif-cache-dir")
    excluded = {a for a in args.exclude_accessions.split(",") if a}

    min_interval = args.min_interval
    if min_interval is None:
        min_interval = 0.11 if args.api_key else 0.4
    limiter = RateLimiter(min_interval)
    args.cache_dir.mkdir(parents=True, exist_ok=True)
    acc_cache_path = args.cache_dir / "accession2taxid.json"
    lin_cache_path = args.cache_dir / "taxid2lineage.json"

    # Full-coverage hits anchor the call (best identity, identity ceiling).
    # Partial hits (min_partial_coverage <= coverage < min_query_coverage)
    # can't anchor anything, but are no longer ignored outright: a partial
    # hit clearly closer than the best full-coverage hit, pointing at a
    # different taxon, is real contrary evidence. Ignoring it let the LCA
    # fall back to a weaker full-coverage hit and name the wrong taxon
    # (mock community: Bombylius reads at 92% over 70-79% coverage were
    # dropped, leaving 87.5% Psychodidae hits to name the OTU). Single-
    # primer reads are prone to this, since they can carry non-target
    # sequence that lowers coverage without making the match less real.
    hits_by_query = defaultdict(list)
    partial_by_query = defaultdict(list)
    excluded_by_query = defaultdict(list)
    with open(args.blast_tsv) as fh:
        for line in fh:
            if not line.strip():
                continue
            qseqid, sseqid, pident, qcovhsp = line.rstrip("\n").split("\t")
            acc = clean_sseqid(sseqid)
            if acc in excluded:
                excluded_by_query[qseqid].append((acc, float(pident)))
                continue
            cov = float(qcovhsp) / 100.0
            if cov >= args.min_query_coverage:
                hits_by_query[qseqid].append((acc, float(pident)))
            elif cov >= args.min_partial_coverage:
                partial_by_query[qseqid].append((acc, float(pident)))

    all_accessions = sorted({sseqid for d in (hits_by_query, partial_by_query)
                             for hits in d.values() for sseqid, _ in hits})
    with CacheLock(acc_cache_path):
        acc_cache = load_cache(acc_cache_path)
        acc_cache = resolve_taxids(all_accessions, acc_cache, args.email, args.tool,
                                    args.api_key, limiter, args.workers)
        save_cache(acc_cache_path, acc_cache)

    all_taxids = sorted({acc_cache[a] for a in all_accessions if a in acc_cache})
    with CacheLock(lin_cache_path):
        lin_cache = load_cache(lin_cache_path)
        lin_cache = resolve_lineages(all_taxids, lin_cache, args.email, args.tool,
                                      args.api_key, limiter, args.workers)
        save_cache(lin_cache_path, lin_cache)

    otus = []
    n_partial_conflicts = 0
    for qseqid, hits in hits_by_query.items():
        best_identity = max(pident for _, pident in hits) / 100.0
        within_margin = [h for h in hits
                          if best_identity - (h[1] / 100.0) <= args.lca_margin]
        # Only a partial hit CLEARLY closer than the best full-coverage hit
        # (by more than the margin) counts: it shows the full-coverage hits
        # missed the true closest relative. A partial hit merely as close
        # adds nothing -- it matches over a shorter span and says nothing
        # about the uncovered part, where species can differ (barcode_71:
        # a 72%-coverage Calocoris alpestris reference identical over its
        # span was demoting 5,572 reads of 100%-identity C. affinis to genus).
        partial_in_margin = [h for h in partial_by_query.get(qseqid, [])
                             if (h[1] / 100.0) - best_identity > args.lca_margin]
        if partial_in_margin:
            n_partial_conflicts += 1
        within_margin = within_margin + partial_in_margin
        lineages = [lin_cache[str(acc_cache[sseqid])] for sseqid, _ in within_margin
                    if sseqid in acc_cache and str(acc_cache[sseqid]) in lin_cache]
        ceiling = rank_ceiling(best_identity, args.species_identity, args.genus_identity,
                               args.family_identity)
        # An excluded record is worth noting where it would have joined (or
        # led) the within-margin set, i.e. where it could change the call.
        notes = sorted({f"excluded:{acc}" for acc, pident in excluded_by_query.get(qseqid, [])
                        if best_identity - pident / 100.0 <= args.lca_margin})
        otus.append((qseqid, best_identity, len(within_margin), lineages, ceiling, notes))

    # Synonyms can only change a call at genus or species, which the
    # identity ceiling allows only at >= genus_identity: resolve just those
    # names (349 distinct over barcodes 71/53/79/86 + mock, vs 23,405 for
    # every within-margin set).
    accepted = {}
    if args.accepted_names:
        names = sorted({lin["species"] for _, _, _, lineages, ceiling, _ in otus
                        if ceiling in ("genus", "species")
                        for lin in lineages if gbif_check.is_binomial(lin.get("species"))})
        args.gbif_cache_dir.mkdir(parents=True, exist_ok=True)
        accepted_cache_path = args.gbif_cache_dir / "accepted_names.json"
        with gbif_check.CacheLock(accepted_cache_path):
            accepted_cache = gbif_check.load_cache(accepted_cache_path)
            accepted = {n: gbif_check.accepted_species(n, accepted_cache) for n in names}
            gbif_check.save_cache(accepted_cache_path, accepted_cache)

    rows = []
    n_synonym_otus = 0
    for qseqid, best_identity, n_in_margin, lineages, ceiling, notes in otus:
        # The ceiling can only coarsen the LCA; the call is named at the
        # deepest rank at or above it that every within-margin lineage
        # shares. No LCA at all (no resolvable lineage) stays unassigned --
        # it used to report the ceiling rank with a blank or first-hit name.
        final_rank, final_name = call_at(lineages, ceiling)
        if accepted and ceiling in ("genus", "species"):
            mapped = [gbif_check.with_accepted_name(lin, accepted.__getitem__)
                      for lin in lineages]
            synonyms = sorted({f"synonym:{a['species']}>{b['species']}"
                               for a, b in zip(lineages, mapped) if a is not b})
            if synonyms:
                n_synonym_otus += 1
                notes = notes + synonyms
                # Merge, never split (module docstring): NCBI's call stands
                # where it is finer; on a tie the accepted name wins, so one
                # species keeps one name across OTUs.
                m_rank, m_name = call_at(mapped, ceiling)
                if m_rank is not None and (final_rank is None
                                           or RANK_ORDER[m_rank] >= RANK_ORDER[final_rank]):
                    final_rank, final_name = m_rank, m_name

        rows.append((qseqid, final_rank or "unassigned", final_name or "",
                      f"{best_identity:.4f}", n_in_margin, "; ".join(notes)))

    # OTUs with zero surviving BLAST hits (coverage-filtered or no hits at all)
    # never entered hits_by_query -- caller passes the full OTU id list via
    # the blast TSV's absence, so nothing to do here; downstream (taxa_table)
    # is responsible for joining against the full OTU set and marking gaps
    # as "unassigned" rather than silently dropping them.

    with open(args.out, "w") as f:
        f.write("otu\trank\ttaxon\tbest_identity\tn_hits_in_margin\tname_notes\n")
        for row in rows:
            f.write("\t".join(str(x) for x in row) + "\n")

    n_excluded_otus = sum(1 for row in rows if "excluded:" in row[-1])
    print(f"assigned {len(rows)} OTUs ({n_partial_conflicts} with partial-coverage hits "
          f"joining the LCA set; {n_synonym_otus} with synonyms mapped to GBIF accepted "
          f"names; {n_excluded_otus} with an excluded record near the best hit) -> {args.out}",
          file=sys.stderr)


if __name__ == "__main__":
    main()
