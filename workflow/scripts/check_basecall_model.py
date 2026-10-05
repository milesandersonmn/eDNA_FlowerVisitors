#!/usr/bin/env python3
"""Verify a barcode's basecall model and write it to the output marker file
so rule polish can resolve the right medaka model per barcode.

Exists because barcode_71's own read headers (basecall_model_version_id=)
disagreed with what LMU verbally reported (fast vs SUP) -- see
docs/demux_diagnostics.md. Extended because barcode16 (a separate, earlier
sequencing run) turned out to use a DIFFERENT basecall model (SUP v4.3.0)
than barcode_71/53/79/86 (fast v5.0.0) -- a single global expected model
would have either rejected barcode16 outright or, worse, silently let the
wrong medaka model through if the check were relaxed instead of made
per-barcode.

Fails loudly (nonzero exit) if a barcode's reads report NO basecall model,
MULTIPLE different ones (inconsistent provenance within one file), or a
model that isn't in config.basecalling.medaka_model_by_basecall_model --
a human should add the right medaka model mapping for a newly-seen
basecall model, not have this guess one.
"""
import argparse
import gzip
import re
import sys


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fastq", required=True)
    ap.add_argument("--known-models", required=True,
                     help="comma-separated basecall_model_version_id values this "
                          "project has a medaka mapping for (config.basecalling."
                          "medaka_model_by_basecall_model keys)")
    ap.add_argument("--n-reads", type=int, default=100,
                     help="how many read headers to check (default: 100)")
    ap.add_argument("--out", required=True, help="marker file: writes the "
                     "confirmed basecall_model_version_id on success")
    args = ap.parse_args()

    known_models = set(args.known_models.split(","))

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

    if len(seen_models) > 1:
        sys.exit(f"Inconsistent basecall_model_version_id within {args.fastq}: "
                  f"{', '.join(sorted(seen_models))} -- this barcode's reads don't "
                  f"all agree on a basecall model, investigate before polishing.")

    model = seen_models.pop()
    if model not in known_models:
        sys.exit(
            f"Basecall model {model!r} for {args.fastq} has no medaka mapping.\n"
            f"  known models (config.basecalling.medaka_model_by_basecall_model): "
            f"{', '.join(sorted(known_models))}\n"
            f"Add this basecall model's matching medaka model to config.yaml before "
            f"running polish -- don't assume an existing mapping applies."
        )

    with open(args.out, "w") as f:
        f.write(model)
    print(f"Basecall model confirmed: {model} ({n_checked} reads checked)",
          file=sys.stderr)


if __name__ == "__main__":
    main()
