#!/usr/bin/env python3
"""Recover incomplete-extension reads from the 'unknown' demux bin.

A read with a real forward primer but no valid reverse-primer pair lands
in 'unknown' -- our linked-adapter search requires both ends. Some of
these are genuinely incomplete PCR extension products (polymerase
drop-off before completing a full-length amplicon, particularly likely
for longer targets under competition each cycle -- see the LCO_HCO
primer-competition finding in docs/demux_diagnostics.md), not noise.

Distinguishing real single-primer matches from chance/spurious ones:
cutadapt's error-tolerant search finds short primers essentially
anywhere in a read purely by chance at scale. A REAL primer match
clusters tightly at one (or a few, per-primer) consistent position
across many independent reads; chance matches scatter across the whole
read. Position windows below were derived empirically (see
docs/demux_diagnostics.md) by checking match-position histograms on a
broad, non-length-filtered sample of the unknown bin.

This is deliberately a secondary/exploratory tier, not folded into the
primary 8-bin pipeline: there is no defined product-length window (the
3' end is wherever extension stopped, not primer-defined) and no mock-
community calibration for this category. Kept separate, downstream of
here through cluster+polish unchanged -- the existing real-alignment
eligibility check in polish_clusters.py is the actual arbiter of
whether a given cluster holds up, not this position filter alone.
"""
import argparse
import gzip
import re
import subprocess
import sys
import tempfile
from pathlib import Path

# name -> (primer sequence, [(window_lo, window_hi), ...])
FORWARD_PRIMERS = {
    "LCO1490":   ("GGTCAACAAATCATAAAGATATTGG",       [(65, 82)]),
    "ZBJArtF1c": ("AGATATTGGAACWTTATATTTTATTTTTGG",  [(65, 82)]),
    "HymCOIF":   ("TAAGAATAATTATTCGWATAGAATTAAG",    [(43, 52), (125, 138)]),
    "LepiLucF":  ("GGAATTTGAGCAGGAATAG",              [(13, 21), (95, 105)]),
}


def in_any_window(pos, windows):
    return any(lo <= pos <= hi for lo, hi in windows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--unknown-fastq", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--error-rate", type=float, default=0.15)
    ap.add_argument("--min-length", type=int, default=100,
                     help="minimum bases past the primer to bother keeping")
    ap.add_argument("--max-length", type=int, default=850)
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--tmpdir", default=None,
                     help="base dir for scratch files (default: system temp, "
                          "e.g. /tmp -- may be a small tmpfs; pass a real-disk "
                          "path for large bins, see polish_clusters.py)")
    args = ap.parse_args()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    if args.tmpdir:
        Path(args.tmpdir).mkdir(parents=True, exist_ok=True)
    workdir = Path(tempfile.mkdtemp(prefix="incomplete_", dir=args.tmpdir))

    adapters = []
    for name, (seq, _) in FORWARD_PRIMERS.items():
        adapters += ["-g", f"{name}={seq}"]

    info_file = workdir / "info.txt"
    subprocess.run(
        ["cutadapt", "--revcomp", "-e", str(args.error_rate), "-j", str(args.threads),
         *adapters, "--info-file", str(info_file), "-o", "/dev/null", args.unknown_fastq],
        check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
    )

    # id -> (primer_name, match_end) for matches in a valid window; match_end
    # is where trimming should start, mirroring cutadapt's own 5'-adapter
    # behaviour of removing the adapter plus everything before it.
    keep = {}
    with open(info_file) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) != 12:
                continue
            rid = f[0].split()[0]
            name = f[7]
            pos = int(f[2])
            end = int(f[3])
            if name in FORWARD_PRIMERS and in_any_window(pos, FORWARD_PRIMERS[name][1]):
                keep[rid] = (name, end)

    print(f"reads with position-verified forward primer: {len(keep)}", file=sys.stderr)

    out_handles = {name: gzip.open(outdir / f"{name}_incomplete.fastq.gz", "wt")
                   for name in FORWARD_PRIMERS}
    written = {name: 0 for name in FORWARD_PRIMERS}
    opener = gzip.open if args.unknown_fastq.endswith(".gz") else open
    with opener(args.unknown_fastq, "rt") as fh:
        while True:
            h = fh.readline()
            if not h:
                break
            s = fh.readline(); p = fh.readline(); q = fh.readline()
            rid = h[1:].split()[0]
            if rid not in keep:
                continue
            name, end = keep[rid]
            seq, qual = s.strip(), q.strip()
            trimmed_seq, trimmed_qual = seq[end:], qual[end:]
            trimmed_len = len(trimmed_seq)
            if not (args.min_length <= trimmed_len <= args.max_length):
                continue
            out_handles[name].write(f"{h.strip()}\n{trimmed_seq}\n+\n{trimmed_qual}\n")
            written[name] += 1

    for name, fh in out_handles.items():
        fh.close()
        print(f"{name}_incomplete: {written[name]} reads", file=sys.stderr)

    import shutil
    shutil.rmtree(workdir, ignore_errors=True)


if __name__ == "__main__":
    main()
