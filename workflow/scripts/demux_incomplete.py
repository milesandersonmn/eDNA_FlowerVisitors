#!/usr/bin/env python3
"""Recover incomplete-extension reads from the 'unknown' demux bin.

A read with a real panel primer (forward or reverse) but no valid pair lands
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
read. Position windows are derived per barcode, at run time, from that
barcode's own match-position histogram (derive_windows below). They were
originally hardcoded from barcode_71's histograms (see
docs/demux_diagnostics.md), which silently recovered nothing on runs with
a different read layout; see docs/mock_community_validation.md for the
mock-community test of this change.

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

# Primers searched for single-primer recovery: every primer in the panel,
# forward AND reverse. Reverse primers were originally left out; a read
# carrying only a reverse primer (e.g. mock community Anthophora plumipes,
# mlCOIintR only) could never be recovered.
def load_primers(path):
    primers, name = {}, None
    for line in open(path):
        line = line.strip()
        if not line or line.startswith(";"):
            continue
        if line.startswith(">"):
            name = line[1:]
        else:
            primers[name] = line
    return primers


# Position windows are DERIVED PER BARCODE from that barcode's own match-
# position histogram, not hardcoded. The hardcoded windows (measured on
# barcode_71's read layout: LCO1490/ZBJArtF1c 65-82, HymCOIF 43-52 and
# 125-138, LepiLucF 13-21 and 95-105) recovered ZERO reads on every mock
# replicate and on barcode16, which come from other sequencing runs with a
# different leader length before the primer (mock ZBJArtF1c sits at ~4 bp).
# Same principle as before: a real primer piles up at one consistent
# position across many reads; chance matches spread out flat.
def derive_windows(positions, width, min_reads, min_fold, max_peaks=2):
    """positions: list of match start positions for one primer.
    Returns up to max_peaks (lo, hi) windows whose read count is at least
    min_reads and at least min_fold x the mean count of all width-bp windows
    (the flat chance-match background)."""
    if not positions:
        return []
    top = max(positions) + 1
    hist = [0] * (top + width)
    for x in positions:
        hist[x] += 1
    sums = [sum(hist[i:i + width]) for i in range(top)]
    background = sum(sums) / len(sums)
    windows = []
    masked = [False] * top
    for _ in range(max_peaks):
        cand = [(c, i) for i, c in enumerate(sums) if not masked[i]]
        if not cand:
            break
        c, i = max(cand)
        if c < min_reads or c < min_fold * background:
            break
        windows.append((i, i + width - 1))
        for j in range(max(0, i - width), min(top, i + 2 * width)):
            masked[j] = True
    return windows


def in_any_window(pos, windows):
    return any(lo <= pos <= hi for lo, hi in windows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--unknown-fastq", required=True)
    ap.add_argument("--primers", required=True, help="config/primers.fasta")
    ap.add_argument("--window-width", type=int, default=18)
    ap.add_argument("--min-match-fraction", type=float, default=0.85,
                    help="minimum aligned length as a fraction of the primer length")
    ap.add_argument("--min-window-reads", type=int, default=20)
    ap.add_argument("--min-window-fold", type=float, default=10.0)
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

    PRIMERS = load_primers(args.primers)
    adapters = []
    for name, seq in PRIMERS.items():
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
    matches = []  # (rid, name, start, end)
    with open(info_file) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            # cutadapt's info file is tab-separated, but the READ NAME column
            # can itself contain tabs: Dorado writes its per-read tags
            # (qs:f:, ch:i:, RG:Z:, ...) tab-separated into the FASTQ header
            # on some runs (the mock community, barcode16). A fixed
            # `len(f) == 12` check then rejected EVERY line for those runs --
            # the real reason single-primer recovery returned 0 reads there.
            # Parse from the right instead: a matched line ends in 11 fixed
            # columns after the name.
            # unmatched lines end in (-1, sequence, qualities)
            if len(f) < 12 or f[-3] == "-1" or not f[-10].isdigit():
                continue
            f = ["\t".join(f[:-11])] + f[-11:]
            name, start, end = f[7], int(f[2]), int(f[3])
            # Full-length matches only: cutadapt -g also accepts a PARTIAL
            # primer overhanging the read's 5' end, which piles up at
            # position 0 and looks like a real peak (seen on barcode 53:
            # HCO2198/LepR1/LepiLuc "windows" at 0-17).
            if name in PRIMERS and end - start >= args.min_match_fraction * len(PRIMERS[name]):
                matches.append((f[0].split()[0], name, start, end))

    by_primer = {}
    for _, name, pos, _ in matches:
        by_primer.setdefault(name, []).append(pos)
    windows = {name: derive_windows(by_primer.get(name, []), args.window_width,
                                    args.min_window_reads, args.min_window_fold)
               for name in PRIMERS}
    for name in PRIMERS:
        print(f"{name}: {len(by_primer.get(name, []))} matches, derived windows {windows[name]}",
              file=sys.stderr)

    keep = {}
    for rid, name, pos, end in matches:
        if name in windows and in_any_window(pos, windows[name]):
            keep[rid] = (name, end)

    print(f"reads with position-verified single primer: {len(keep)}", file=sys.stderr)

    out_handles = {name: gzip.open(outdir / f"{name}_incomplete.fastq.gz", "wt")
                   for name in PRIMERS}
    written = {name: 0 for name in PRIMERS}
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
