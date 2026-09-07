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
  genus possible, otherwise family-or-coarser only), independent of how
  well the within-margin hits agree with each other. A single ~95%-identity
  best hit shouldn't be called to species just because nothing else beat it.
The final rank is whichever of the two is COARSER -- neither mechanism can
push the call to a finer resolution than the other allows.

Query coverage is checked per hit (config taxonomy.min_query_coverage,
matching the project's established dedup/-aL coverage-blindness lesson --
see docs/cluster_polish_diagnostics.md and cross_bin_dedup.py): a short
partial alignment that happens to be high-identity over its own short span
must not be allowed to anchor a species-level call.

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
import json
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from collections import defaultdict
from pathlib import Path

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
RANKS = ["superkingdom", "kingdom", "phylum", "class", "order", "family", "genus", "species"]
RANK_ORDER = {r: i for i, r in enumerate(RANKS)}


def http_get(url, params, retries=5):
    query = urllib.parse.urlencode(params)
    full_url = f"{url}?{query}"
    last_err = None
    for attempt in range(retries):
        try:
            with urllib.request.urlopen(full_url, timeout=60) as resp:
                return resp.read()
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


def resolve_taxids(accessions, cache, email, tool, api_key, delay):
    """accession.version -> taxid, via esummary, batched, cached."""
    missing = [a for a in accessions if a not in cache]
    for i in range(0, len(missing), 200):
        batch = missing[i:i + 200]
        params = {"db": "nuccore", "id": ",".join(batch), "retmode": "json",
                   "email": email, "tool": tool}
        if api_key:
            params["api_key"] = api_key
        data = json.loads(http_get(f"{EUTILS}/esummary.fcgi", params))
        result = data.get("result", {})
        for uid in result.get("uids", []):
            doc = result[uid]
            acc = doc.get("accessionversion") or doc.get("caption")
            taxid = doc.get("taxid")
            if acc and taxid:
                cache[acc] = taxid
        time.sleep(delay)
    return cache


def resolve_lineages(taxids, cache, email, tool, api_key, delay):
    """taxid -> {rank: name}, via efetch taxonomy XML, batched, cached."""
    missing = [str(t) for t in taxids if str(t) not in cache]
    for i in range(0, len(missing), 200):
        batch = missing[i:i + 200]
        params = {"db": "taxonomy", "id": ",".join(batch), "retmode": "xml",
                   "email": email, "tool": tool}
        if api_key:
            params["api_key"] = api_key
        xml_bytes = http_get(f"{EUTILS}/efetch.fcgi", params)
        root = ET.fromstring(xml_bytes)
        for taxon in root.findall("Taxon"):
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
            cache[tid] = lineage
        time.sleep(delay)
    return cache


def lca_of(lineages):
    """Deepest rank at which every lineage in the list agrees on a name."""
    for rank in reversed(RANKS):
        names = {lin.get(rank) for lin in lineages}
        if len(names) == 1 and None not in names:
            return rank, names.pop()
    return None, None


def rank_ceiling(best_identity, species_identity, genus_identity):
    if best_identity >= species_identity:
        return "species"
    if best_identity >= genus_identity:
        return "genus"
    return None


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
    ap.add_argument("--min-query-coverage", type=float, required=True)
    ap.add_argument("--cache-dir", required=True, type=Path)
    ap.add_argument("--email", required=True)
    ap.add_argument("--tool", default="eDNA_FlowerVisitors_lca")
    ap.add_argument("--api-key", default=None)
    ap.add_argument("--delay", type=float, default=None)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    delay = args.delay if args.delay is not None else (0.11 if args.api_key else 0.4)
    args.cache_dir.mkdir(parents=True, exist_ok=True)
    acc_cache_path = args.cache_dir / "accession2taxid.json"
    lin_cache_path = args.cache_dir / "taxid2lineage.json"
    acc_cache = load_cache(acc_cache_path)
    lin_cache = load_cache(lin_cache_path)

    hits_by_query = defaultdict(list)
    with open(args.blast_tsv) as fh:
        for line in fh:
            if not line.strip():
                continue
            qseqid, sseqid, pident, qcovhsp = line.rstrip("\n").split("\t")
            if float(qcovhsp) / 100.0 < args.min_query_coverage:
                continue
            hits_by_query[qseqid].append((sseqid, float(pident)))

    all_accessions = sorted({sseqid for hits in hits_by_query.values() for sseqid, _ in hits})
    acc_cache = resolve_taxids(all_accessions, acc_cache, args.email, args.tool,
                                args.api_key, delay)
    save_cache(acc_cache_path, acc_cache)

    all_taxids = sorted({acc_cache[a] for a in all_accessions if a in acc_cache})
    lin_cache = resolve_lineages(all_taxids, lin_cache, args.email, args.tool,
                                  args.api_key, delay)
    save_cache(lin_cache_path, lin_cache)

    rows = []
    for qseqid, hits in hits_by_query.items():
        best_identity = max(pident for _, pident in hits) / 100.0
        within_margin = [h for h in hits
                          if best_identity - (h[1] / 100.0) <= args.lca_margin]
        lineages = [lin_cache[str(acc_cache[sseqid])] for sseqid, _ in within_margin
                    if sseqid in acc_cache and str(acc_cache[sseqid]) in lin_cache]

        lca_rank, lca_name = lca_of(lineages)
        ceiling = rank_ceiling(best_identity, args.species_identity, args.genus_identity)
        final_rank = coarser(lca_rank, ceiling)
        final_name = lineages[0].get(final_rank) if lineages and final_rank else lca_name

        rows.append((qseqid, final_rank or "unassigned", final_name or "",
                      f"{best_identity:.4f}", len(within_margin)))

    # OTUs with zero surviving BLAST hits (coverage-filtered or no hits at all)
    # never entered hits_by_query -- caller passes the full OTU id list via
    # the blast TSV's absence, so nothing to do here; downstream (taxa_table)
    # is responsible for joining against the full OTU set and marking gaps
    # as "unassigned" rather than silently dropping them.

    with open(args.out, "w") as f:
        f.write("otu\trank\ttaxon\tbest_identity\tn_hits_in_margin\n")
        for row in rows:
            f.write("\t".join(str(x) for x in row) + "\n")

    print(f"assigned {len(rows)} OTUs -> {args.out}", file=sys.stderr)


if __name__ == "__main__":
    main()
