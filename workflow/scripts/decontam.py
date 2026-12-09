#!/usr/bin/env python3
"""Decontamination flags for one sample's taxa, against its own sequencing
run: the run's negative control(s) and the run's other samples. Flags
only -- nothing is dropped.

Barcode 93, the negative control of the field run (barcodes 71/53/79/86),
holds 113,691 reads: 79% HymCOI/LepR1 primer dimers, 19% without a
primer, and 289 reads (0.25%) of insect DNA -- a few reads each of the
run's large signals (docs/taxonomy_diagnostics.md). Barcode 79's
Stictopleurus punctatonervosus (540k reads), for example, put 10 reads
into the control (0.002%) and 20-44 into each other field sample
(0.004-0.008%). Two flags follow:

  at_control_level    the sample holds fewer than --control-factor times
                      the control's reads for the taxon
  possible_crosstalk  the sample holds at most --crosstalk-fraction of the
                      taxon's largest count in another sample of the run

A table's reads "for" a taxon: rows naming the taxon or anything below
it, and in the control also, for a species, rows naming only its genus.
The control's insect reads are mostly single unpolished reads (202 of its
216 insect clusters), named no finer than genus or family at fast-basecall
identity, so species names alone would miss most of them: 7 of the 19
species found in all four field samples are named in the control, at
species or genus level. Family-level reads are not counted against a
species or genus: they cannot be attributed to one. The run's other
samples count a species' own reads only (see ReadsFor).

Both flags need a negative control in the run: the first uses it, and the
second's fraction was set from it. Samples of a run without one get
no_control and no flags (the mock community and barcode 16, from other
runs); a negative control itself gets negative_control.

Output: the sample's taxon_summary rows plus control_reads (the largest
over the run's controls), top_other_reads / top_other_sample (the run's
other sample with the most reads for the taxon) and decontam: pass, a
comma-joined list of the flags, no_control or negative_control.

The OTU read-support helpers below (parse_clstr, parse_sizes,
total_read_support) are shared with confidence_tier.py and
replicate_consistency.py.
"""
import argparse
import csv
import json
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

RANKS = ["superkingdom", "kingdom", "phylum", "class", "order", "family", "genus", "species"]
BINOMIAL = re.compile(r"^[A-Z][a-z]+ [a-z][a-z-]+$")  # as gbif_check.is_binomial


def parse_clstr(path):
    """cd-hit .clstr -> {representative_id: [member_id, ...]}."""
    clusters = {}
    cur_members = []

    def flush():
        if not cur_members:
            return
        rep = next((m for m, is_rep in cur_members if is_rep), cur_members[0][0])
        clusters[rep] = [m for m, _ in cur_members]

    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">Cluster"):
                flush()
                cur_members = []
            elif line.strip():
                m = re.search(r">(\S+?)\.\.\.\s*(\*)?", line)
                if m:
                    cur_members.append((m.group(1), m.group(2) == "*"))
        flush()
    return clusters


def parse_sizes(consensus_clean_path):
    """consensus_clean headers -> {id: size}. Requires the chimera header-restore fix."""
    sizes = {}
    with open(consensus_clean_path) as fh:
        for line in fh:
            if line.startswith(">"):
                header = line[1:].strip()
                seq_id = header.split()[0]
                m = re.search(r"size=(\d+)", header)
                if m is None:
                    raise ValueError(
                        f"no size=N in header for {seq_id!r} in {consensus_clean_path} -- "
                        "is this file from before the chimera_filter header-restore fix? "
                        "(see workflow/scripts/restore_chimera_headers.py)"
                    )
                sizes[seq_id] = int(m.group(1))
    return sizes


def total_read_support(clstr, sizes):
    return {otu: sum(sizes.get(m, 0) for m in members) for otu, members in clstr.items()}


def ancestors_by_name(taxid2lineage):
    """name -> {rank: name} of the ranks above it, from lca.py's lineage cache."""
    out = defaultdict(dict)
    for lin in taxid2lineage.values():
        for i, rank in enumerate(RANKS):
            name = lin.get(rank)
            if name:
                above = out[name]
                for r in RANKS[:i]:
                    if lin.get(r) and r not in above:
                        above[r] = lin[r]
    return out


def lineage_of(rank, name, index):
    """{rank: name} for a call and every rank above it. A binomial missing
    from NCBI's lineages (a GBIF accepted name) takes its genus's."""
    lin = dict(index.get(name, {}))
    if rank == "species" and "genus" not in lin and BINOMIAL.match(name):
        genus = name.split()[0]
        lin["genus"] = genus
        for r, n in index.get(genus, {}).items():
            lin.setdefault(r, n)
    lin[rank] = name
    return lin


class ReadsFor:
    """One sample's reads for any taxon: rows naming it or anything below
    it, plus -- for a species, with_genus -- rows naming only its genus.

    with_genus is for the control: its reads seldom reach species. Not for
    the run's other samples: their genus-level reads are mostly a dominant
    congener's (barcode_53: 780k reads named only Meligethes, mostly M.
    planiusculus), which says nothing about leaked reads of another species."""

    def __init__(self, rows, index, with_genus):
        self.named = Counter()
        self.within = Counter()
        for row in rows:
            rank, name, n = row["rank"], row["taxon"], int(row["total_reads"])
            self.named[(rank, name)] += n
            for r, a in lineage_of(rank, name, index).items():
                self.within[(r, a)] += n
        self.index = index
        self.with_genus = with_genus

    def __call__(self, rank, name):
        n = self.within[(rank, name)]
        if rank == "species" and self.with_genus:
            genus = lineage_of(rank, name, self.index).get("genus")
            if genus:
                n += self.named[("genus", genus)]
        return n


def load_rows(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sample", required=True, help="the sample's taxon_summary.tsv")
    ap.add_argument("--sample-type", required=True, help="config/samples.tsv sample_type")
    ap.add_argument("--controls", nargs="*", default=[],
                    help="taxon_summary.tsv of the run's negative controls")
    ap.add_argument("--others", nargs="*", default=[],
                    help="taxon_summary.tsv of the run's other samples (not controls)")
    ap.add_argument("--lineage-cache", required=True, type=Path,
                    help="lca.py's taxid2lineage.json")
    ap.add_argument("--control-factor", type=float, required=True)
    ap.add_argument("--crosstalk-fraction", type=float, required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    rows = load_rows(args.sample)
    fieldnames = list(rows[0].keys()) if rows else ["rank", "taxon", "total_reads"]
    fieldnames += ["control_reads", "top_other_reads", "top_other_sample", "decontam"]
    status = Counter()
    flagged_reads = Counter()

    if args.sample_type == "negative_control" or not args.controls:
        label = "negative_control" if args.sample_type == "negative_control" else "no_control"
        for row in rows:
            row.update(control_reads="", top_other_reads="", top_other_sample="", decontam=label)
            status[label] += 1
    else:
        index = ancestors_by_name(json.loads(args.lineage_cache.read_text()))
        controls = [ReadsFor(load_rows(p), index, with_genus=True) for p in args.controls]
        others = [(Path(p).parent.name, ReadsFor(load_rows(p), index, with_genus=False))
                  for p in args.others]
        for row in rows:
            rank, name, n = row["rank"], row["taxon"], int(row["total_reads"])
            control = max(c(rank, name) for c in controls)
            top, top_sample = max(((o(rank, name), bc) for bc, o in others), default=(0, ""))
            flags = []
            if n < args.control_factor * control:
                flags.append("at_control_level")
            if top and n <= args.crosstalk_fraction * top:
                flags.append("possible_crosstalk")
            label = ",".join(flags) or "pass"
            row.update(control_reads=control, top_other_reads=top,
                       top_other_sample=top_sample if top else "", decontam=label)
            status[label] += 1
            flagged_reads[label] += n

    with open(args.out, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)

    print(f"{len(rows)} taxa: " + ", ".join(
        f"{k} {v}" + (f" ({flagged_reads[k]:,} reads)" if k in flagged_reads else "")
        for k, v in sorted(status.items())) + f" -> {args.out}", file=sys.stderr)


if __name__ == "__main__":
    main()
