#!/usr/bin/env python3
"""Check the linked read files against config/samples.tsv before a run.

    python3 resources/check_reads.py                  # every read of every file
    python3 resources/check_reads.py --max-reads 1000 # a quick look

Reads each resources/reads/{barcode}.fastq.gz (except samples.tsv's
skip=yes rows) and lists its reads and the run ID, barcode name and
basecall model in the read headers. Fails (exit 1) when a file's reads
carry another run ID than samples.tsv's run_id or another barcode than
the file's name, more than one of either, none at all, or when a file is
damaged, empty or not in samples.tsv. Rule decontam groups samples by
run_id, and the run IDs of most barcodes were taken from the thesis, not
from their reads: a wrong one, or reads linked under the wrong barcode,
would give wrong flags without any error.

Warns, without failing, about rows of a run that have no reads file yet
and about runs with no negative control linked (decontam then flags
every taxon of the run no_control). The basecall model is only listed:
rule check_basecall_model stops a barcode whose model has no medaka
model in config.yaml.

Standard library only, so it runs before any environment is set up.
"""
import argparse
import collections
import concurrent.futures
import csv
import gzip
import os
import re
import sys
import time
import zlib
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
UUID = rb"[0-9a-f]{8}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{12}"
# Old headers: "runid=<uuid> ... barcode=barcode71"; newer Dorado headers:
# SAM tags, "RG:Z:<run uuid>_<model>_barcode01 ... SM:Z:barcode01".
RUN_ID = re.compile(rb"(?:\brunid=|\tRG:Z:)(" + UUID + rb")")
BARCODE = re.compile(rb"(?:\sbarcode=|\tal:Z:|\tSM:Z:)(\S+)")
MODEL = re.compile(rb"dna_r\d+\.\d+\.\d+_e\d+\.\d+_\d+bps_\w+@v[\d.]+")  # as check_basecall_model.py
NUMBER = re.compile(r"(\d+)$")


def scan(path, max_reads):
    """Reads in a FASTQ, and how many carry each run ID, barcode name and
    basecall model (None: not found in the header)."""
    counts = {"run": collections.Counter(), "barcode": collections.Counter(),
              "model": collections.Counter()}
    n = 0
    start = time.time()
    try:
        with gzip.open(path, "rb") as fh:
            for i, line in enumerate(fh):
                if i % 4:
                    continue
                if max_reads and n >= max_reads:
                    break
                if not line.startswith(b"@"):
                    return {"error": f"not FASTQ: line {i + 1} is no read header"}
                n += 1
                for key, pattern in (("run", RUN_ID), ("barcode", BARCODE), ("model", MODEL)):
                    m = pattern.search(line)
                    counts[key][(m.group(1) if m.groups() else m.group(0)).decode() if m else None] += 1
    except (OSError, EOFError, zlib.error) as e:
        return {"error": f"unreadable ({type(e).__name__}: {e})"}
    return {"reads": n, "seconds": time.time() - start, **counts}


def problems(barcode, row, result):
    """What's wrong with one scanned file, as short sentences."""
    if "error" in result:
        return [result["error"]]
    if result["reads"] == 0:
        return ["no reads"]
    found = []
    runs, labels = result["run"], result["barcode"]
    if None in runs:
        found.append(f"{runs[None]} reads without a run ID")
    run_ids = sorted(r for r in runs if r)
    if len(run_ids) > 1:
        found.append("reads from several runs: " + ", ".join(f"{r} ({runs[r]})" for r in run_ids))
    elif run_ids and row["run_id"] and run_ids[0] != row["run_id"]:
        found.append(f"run {run_ids[0]} in the reads, {row['run_id']} in samples.tsv")
    if None in labels:
        found.append(f"{labels[None]} reads without a barcode name")
    names = sorted(b for b in labels if b)
    if len(names) > 1:
        found.append("several barcodes: " + ", ".join(f"{b} ({labels[b]})" for b in names))
    elif names:
        own, theirs = NUMBER.search(barcode), NUMBER.search(names[0])
        if own and theirs and int(own.group(1)) != int(theirs.group(1)):
            found.append(f"reads of {names[0]} in the file of barcode {barcode}")
    return found


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--samples", type=Path, default=ROOT / "config/samples.tsv")
    ap.add_argument("--reads-dir", type=Path, default=ROOT / "resources/reads")
    ap.add_argument("--max-reads", type=int, default=0,
                    help="check only the first N reads of each file (default: all)")
    ap.add_argument("--workers", type=int, default=min(8, os.cpu_count() or 1),
                    help="files read in parallel (default: %(default)s)")
    args = ap.parse_args()

    with open(args.samples, newline="") as f:
        rows = {r["barcode"]: r for r in csv.DictReader(f, delimiter="\t", quoting=csv.QUOTE_NONE)}
    files = {p.name.split(".")[0]: p for p in sorted(args.reads_dir.glob("*.fastq.gz"))}
    if not files:
        sys.exit(f"no *.fastq.gz in {args.reads_dir}")

    report, errors = {}, 0
    for barcode in files:
        if barcode not in rows:
            report[barcode] = (None, ["not in samples.tsv: the pipeline cannot analyse it"])
            errors += 1
        elif rows[barcode].get("skip") == "yes":
            report[barcode] = (None, ["skip=yes: not analysed, not checked"])
    todo = [b for b in files if b not in report]
    print(f"reading {len(todo)} files ({'all reads' if not args.max_reads else f'first {args.max_reads} reads'}"
          f", {args.workers} at a time)", file=sys.stderr)
    with concurrent.futures.ProcessPoolExecutor(args.workers) as pool:
        futures = {pool.submit(scan, files[b], args.max_reads): b for b in todo}
        for done, future in enumerate(concurrent.futures.as_completed(futures), 1):
            barcode = futures[future]
            result = future.result()
            found = problems(barcode, rows[barcode], result)
            errors += bool(found)
            report[barcode] = (result, found)
            print(f"  [{done}/{len(todo)}] {barcode}: "
                  f"{'; '.join(found) if found else 'ok'}", file=sys.stderr)

    def top(counter):
        values = [v for v in counter if v]
        return ",".join(values) if values else "-"

    print(f"{'barcode':8} {'sample':8} {'type':16} {'reads':>10}  {'run':8}  {'barcode name':13} "
          f"{'model':14} result")
    for barcode in sorted(report, key=lambda b: (not b.isdigit(), int(b) if b.isdigit() else 0, b)):
        result, found = report[barcode]
        row = rows.get(barcode, {})
        if result and "reads" in result:
            columns = (f"{result['reads']:>10,}", top(result["run"])[:8], top(result["barcode"]),
                       ",".join(m.split("bps_")[-1] for m in result["model"] if m) or "-")
        else:
            columns = (f"{'-':>10}", "-", "-", "-")
        status = "; ".join(found) if found else "ok"
        if result is None:
            status = found[0]
        print(f"{barcode:8} {row.get('sample_id', '-'):8} {row.get('sample_type', '-'):16} "
              f"{columns[0]}  {columns[1]:8}  {columns[2]:13} {columns[3]:14} {status}")

    # Per run (samples.tsv run_id) of the files checked: rows still without
    # a reads file, and whether a negative control is linked.
    print()
    warnings = []
    analysed = [b for b in todo if "reads" in report[b][0]]
    runs = sorted({rows[b]["run_id"] for b in analysed})
    for run in runs:
        members = [b for b, r in rows.items() if r["run_id"] == run and r.get("skip") != "yes"]
        if not run:
            warnings.append(f"no run_id in samples.tsv for {', '.join(b for b in analysed if not rows[b]['run_id'])}: "
                            f"decontam flags their taxa no_control")
            continue
        missing = [b for b in members if b not in files]
        linked = [b for b in members if b in files]
        controls = [b for b in linked if rows[b]["sample_type"] == "negative_control"]
        line = (f"run {run[:8]}: {len(linked)} of its {len(members)} samples.tsv rows linked, "
                f"negative control: {', '.join(controls) if controls else 'none linked'}")
        print(line)
        if missing:
            warnings.append(f"run {run[:8]}: no reads file yet for {', '.join(missing)}")
        if not controls:
            warnings.append(f"run {run[:8]}: no negative control linked, decontam flags its taxa no_control")
    for w in warnings:
        print(f"warning: {w}")
    print(f"{len(files)} files: {errors} with problems" + (", see above" if errors else ""))
    sys.exit(1 if errors else 0)


if __name__ == "__main__":
    main()
