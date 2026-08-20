#!/usr/bin/env python3
"""Verify a barcode's actual basecall model matches config["basecalling"]["model"].

Exists because barcode_71's own read headers (basecall_model_version_id=)
disagreed with what LMU verbally reported (fast vs SUP) -- see
docs/demux_diagnostics.md. config.yaml now trusts the header-recorded value,
but that's confirmed for barcode_71 specifically; other barcodes could
plausibly have been basecalled in a different run/session with a different
model. This check catches that per-barcode rather than silently assuming
the config default holds for every barcode in a 90-barcode production run.

Fails loudly (nonzero exit) on any mismatch or missing tag -- a human
should decide how to handle a barcode that doesn't match the configured
model (different medaka model, or config needs a per-barcode override),
not have it silently proceed with a mismatched model.
"""
import argparse
import gzip
import re
import sys


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fastq", required=True)
    ap.add_argument("--expected-model", required=True)
    ap.add_argument("--n-reads", type=int, default=100,
                     help="how many read headers to check (default: 100)")
    ap.add_argument("--out", required=True, help="marker file written on success")
    args = ap.parse_args()

    opener = gzip.open if args.fastq.endswith(".gz") else open
    seen_models = set()
    n_checked = 0
    with opener(args.fastq, "rt") as fh:
        for i, line in enumerate(fh):
            if i % 4 != 0:
                continue
            if n_checked >= args.n_reads:
                break
            m = re.search(r"basecall_model_version_id=(\S+)", line)
            if m:
                seen_models.add(m.group(1))
            n_checked += 1

    if not seen_models:
        sys.exit(f"No basecall_model_version_id found in the first {args.n_reads} "
                  f"read headers of {args.fastq} -- can't verify basecalling "
                  f"provenance. Check the read headers manually before proceeding.")

    if seen_models != {args.expected_model}:
        sys.exit(
            f"Basecall model mismatch for {args.fastq}.\n"
            f"  config.yaml basecalling.model: {args.expected_model}\n"
            f"  actually found in read headers: {', '.join(sorted(seen_models))}\n"
            f"This barcode's medaka model choice (config polish.medaka_model) "
            f"was set assuming the configured model -- verify which is correct "
            f"for THIS barcode before running polish, don't assume the global "
            f"config default holds for every barcode."
        )

    with open(args.out, "w") as f:
        f.write(f"OK: {n_checked} reads checked, all report {args.expected_model}\n")
    print(f"Basecall model confirmed: {args.expected_model} ({n_checked} reads checked)",
          file=sys.stderr)


if __name__ == "__main__":
    main()
