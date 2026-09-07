#!/usr/bin/env python3
"""Fetch Insecta COI + 16S records from NCBI nucleotide (E-utilities) for
the Phase 3 reference database. Stdlib only -- no requests/Biopython
dependency for a one-off data-prep script.

Scope is taxonomic (Insecta, matching what the primer panel targets), not
geographic -- the project spans both German and Madagascar sites, and
NCBI's country metadata is too inconsistent to restrict on reliably.
Geographic plausibility is checked downstream, per sample, in
workflow/rules/taxonomy.smk (range-based flag against the sample's actual
site), not baked into this database.

Fetches concurrently (--workers). Measured directly on a live run before
committing to this design: a single serial fetch loop ran at ~150
records/sec against ~3.4s of per-request latency -- NCBI's own response
time, not our rate limiting (we were running at ~0.29 req/sec, far under
even the unauthenticated 3 req/sec cap). Concurrent workers overlap that
latency instead of serializing behind it; a shared RateLimiter still caps
the aggregate request-ISSUE rate so total load on NCBI stays within their
documented limit regardless of worker count.

Resumable at the batch level: each efetch batch is written to its own
chunk file (outdir/{marker}_chunks/{retstart}.fasta) and skipped if it
already exists, so a killed/interrupted run picks back up from whichever
batches are missing instead of restarting a multi-hour fetch from zero.
Chunks are concatenated into the final per-marker FASTA once all are done.
"""
import argparse
import concurrent.futures
import json
import sys
import threading
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
BATCH = 500

# Length windows exclude whole mitogenomes/genome assemblies -- keeps this a
# barcode-length reference, not a genome archive. Counts checked live against
# NCBI before committing to this scope: ~3.0M COI, ~49K 16S (2026-09-07).
MARKERS = {
    "COI": {
        "term": (
            '"Insecta"[Organism] AND (COI[Gene] OR CO1[Gene] OR '
            '"cytochrome oxidase subunit 1"[Title] OR '
            '"cytochrome c oxidase subunit I"[Title]) AND 200:1000[SLEN]'
        ),
    },
    "16S": {
        "term": (
            '"Insecta"[Organism] AND (16S[Gene] OR '
            '"16S ribosomal RNA"[Title]) AND 100:600[SLEN]'
        ),
    },
}


class RateLimiter:
    """Shared across worker threads -- caps the aggregate request-issue rate,
    not a per-thread rate, so concurrency can't multiply our load on NCBI."""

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


def esearch(term, email, tool, api_key):
    params = {
        "db": "nuccore", "term": term, "retmode": "json",
        "retmax": 0, "usehistory": "y", "email": email, "tool": tool,
    }
    if api_key:
        params["api_key"] = api_key
    data = json.loads(http_get(f"{EUTILS}/esearch.fcgi", params))
    result = data["esearchresult"]
    return int(result["count"]), result["webenv"], result["querykey"]


def efetch_batch(webenv, query_key, retstart, retmax, email, tool, api_key):
    params = {
        "db": "nuccore", "query_key": query_key, "WebEnv": webenv,
        "rettype": "fasta", "retmode": "text",
        "retstart": retstart, "retmax": retmax,
        "email": email, "tool": tool,
    }
    if api_key:
        params["api_key"] = api_key
    return http_get(f"{EUTILS}/efetch.fcgi", params)


def fetch_one_batch(webenv, query_key, retstart, email, tool, api_key, limiter, chunk_path):
    if chunk_path.exists():
        return
    limiter.wait()
    data = efetch_batch(webenv, query_key, retstart, BATCH, email, tool, api_key)
    text = data.decode("utf-8", errors="replace")
    if not text.endswith("\n"):
        text += "\n"
    tmp_path = chunk_path.with_suffix(".tmp")
    tmp_path.write_text(text)
    tmp_path.rename(chunk_path)  # atomic on the same filesystem -- no partial chunks on kill


def fetch_marker(name, term, outdir, email, tool, api_key, limiter, workers):
    outdir.mkdir(parents=True, exist_ok=True)
    chunks_dir = outdir / f"{name}_chunks"
    chunks_dir.mkdir(parents=True, exist_ok=True)

    print(f"[{name}] esearch: {term}", file=sys.stderr)
    count, webenv, query_key = esearch(term, email, tool, api_key)
    print(f"[{name}] {count} records found", file=sys.stderr)

    offsets = list(range(0, count, BATCH))
    chunk_paths = {o: chunks_dir / f"{o:010d}.fasta" for o in offsets}
    pending = [o for o in offsets if not chunk_paths[o].exists()]
    done_count = len(offsets) - len(pending)
    if done_count:
        print(f"[{name}] {done_count}/{len(offsets)} batches already done, resuming", file=sys.stderr)

    progress_lock = threading.Lock()
    completed = [done_count]

    def task(retstart):
        fetch_one_batch(webenv, query_key, retstart, email, tool, api_key, limiter,
                         chunk_paths[retstart])
        with progress_lock:
            completed[0] += 1
            if completed[0] % 20 == 0 or completed[0] == len(offsets):
                print(f"[{name}] {min(completed[0] * BATCH, count)}/{count} "
                      f"({completed[0]}/{len(offsets)} batches)", file=sys.stderr)

    with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as ex:
        futures = [ex.submit(task, o) for o in pending]
        for f in concurrent.futures.as_completed(futures):
            f.result()  # re-raise any worker exception

    fasta_path = outdir / f"{name}.fasta"
    with open(fasta_path, "w") as out:
        for o in offsets:
            out.write(chunk_paths[o].read_text())

    return count, term


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", required=True, type=Path)
    ap.add_argument("--email", required=True,
                     help="required by NCBI E-utilities for bulk/automated use")
    ap.add_argument("--tool", default="eDNA_FlowerVisitors_refdb_build")
    ap.add_argument("--api-key", default=None,
                     help="NCBI API key, raises the rate limit from 3 to 10 req/sec")
    ap.add_argument("--workers", type=int, default=4,
                     help="concurrent efetch requests in flight (default 4 -- "
                          "measured as ~4x serial throughput while staying well "
                          "under NCBI's unauthenticated 3 req/sec cap)")
    ap.add_argument("--min-interval", type=float, default=None,
                     help="minimum seconds between request ISSUES, shared across "
                          "all workers; default 0.4 without an API key (NCBI's 3 "
                          "req/sec limit), 0.11 with one")
    args = ap.parse_args()

    min_interval = args.min_interval
    if min_interval is None:
        min_interval = 0.11 if args.api_key else 0.4
    limiter = RateLimiter(min_interval)

    summary = {}
    for name, spec in MARKERS.items():
        count, term = fetch_marker(name, spec["term"], args.outdir, args.email,
                                    args.tool, args.api_key, limiter, args.workers)
        summary[name] = {"term": term, "count": count}

    (args.outdir / "fetch_summary.json").write_text(json.dumps(summary, indent=2))
    print("done:", json.dumps(summary, indent=2), file=sys.stderr)


if __name__ == "__main__":
    main()
