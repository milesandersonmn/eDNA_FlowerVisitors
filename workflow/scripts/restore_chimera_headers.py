#!/usr/bin/env python3
"""Restore original headers (polished/unpolished + size=N) onto vsearch
--uchime_denovo output.

vsearch silently drops everything in a FASTA header after a ";size=N"
annotation -- confirmed directly (see docs/cluster_polish_diagnostics.md):
">cluster_1;size=9 polished size=9" in becomes ">cluster_1;size=9" out, with
the free-text description gone. chimera.smk's old final cleanup then
stripped even that, leaving bare ">cluster_1" -- silently losing read-
support counts and polished/unpolished status for every OTU downstream of
chimera filtering. The cluster ID itself DOES survive intact through
vsearch, so headers can be reconstructed by joining on it against the
pre-vsearch original.
"""
import argparse
import sys


def strip_size_tag(seq_id):
    """vsearch's own output id is 'cluster_N;size=M' (no space before the
    tag) -- strip that back to the bare 'cluster_N' used everywhere else,
    including in --original's headers, so the join key matches."""
    return seq_id.split(";size=")[0]


def parse_fasta(path):
    """id -> (header_rest, sequence). Multi-line-aware."""
    records = {}
    cur_id = None
    cur_rest = None
    cur_seq = []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if cur_id is not None:
                    records[cur_id] = (cur_rest, "".join(cur_seq))
                header = line[1:]
                parts = header.split(None, 1)
                cur_id = parts[0]
                cur_rest = parts[1] if len(parts) > 1 else ""
                cur_seq = []
            else:
                cur_seq.append(line)
        if cur_id is not None:
            records[cur_id] = (cur_rest, "".join(cur_seq))
    return records


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--original", required=True,
                     help="pre-chimera FASTA with full headers (results/consensus/...)")
    ap.add_argument("--stripped", required=True,
                     help="vsearch --nonchimeras or --chimeras output (truncated headers)")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    original = parse_fasta(args.original)
    stripped = parse_fasta(args.stripped)

    missing = 0
    with open(args.out, "w") as f:
        for raw_id, (_, seq) in stripped.items():
            clean_id = strip_size_tag(raw_id)
            orig_rest = original.get(clean_id, (None, None))[0]
            if orig_rest is None:
                missing += 1
                header = clean_id
            else:
                header = f"{clean_id} {orig_rest}" if orig_rest else clean_id
            f.write(f">{header}\n{seq}\n")

    if missing:
        print(f"WARNING: {missing}/{len(stripped)} ids in {args.stripped} had no "
              f"match in {args.original} -- header restore incomplete for those",
              file=sys.stderr)
    print(f"restored headers for {len(stripped) - missing}/{len(stripped)} records -> {args.out}",
          file=sys.stderr)


if __name__ == "__main__":
    main()
