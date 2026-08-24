#!/usr/bin/env python3
"""Polish cd-hit clusters into consensus sequences (racon -> medaka).

Clusters with >= --min-reads members are batch-polished: one racon call and
one medaka call for the WHOLE bin, not one per cluster. medaka's per-call
model-load overhead (~1-2s) makes per-cluster invocation intractable at the
scale here (tens of thousands of clusters per bin).

Batching safely requires each cluster's reads to be aligned ONLY against
that cluster's own representative -- cd-hit's clustering is greedy and
order-dependent, so a naive multi-target alignment lets minimap2 silently
reassign reads to a neighboring cluster it happens to score better against,
corrupting both consensuses. Fixed by aligning per-cluster (many cheap
minimap2 calls, no target competition possible) and only merging the
already-correct alignment records before the one racon/one medaka call.
Done twice -- once pre-racon, once post-racon -- since racon changes the
draft sequences, requiring realignment against the new draft.

Clusters below --min-reads pass through as their unpolished cd-hit
representative (tagged in the header), not dropped -- the real-vs-noise
call is deferred to Phase 3 (config clustering.min_cluster_size).
"""
import argparse
import gzip
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path


def parse_clstr(clstr_path):
    """Return {cluster_id: [(read_id, length, is_representative), ...]}."""
    members = {}
    cur = None
    with open(clstr_path) as fh:
        for line in fh:
            if line.startswith(">Cluster"):
                cur = line.strip().split()[-1]
                members[cur] = []
            else:
                m = re.search(r">(\S+?)\.\.\.", line)
                length = int(re.search(r"(\d+)nt", line).group(1))
                is_rep = line.strip().endswith("*")
                members[cur].append((m.group(1), length, is_rep))
    return members


def median_length_member(mem):
    """Pick the member whose length is closest to the cluster's median length.

    cd-hit's own pick (longest member, flagged '*') is unsafe to use as the
    polishing draft: cd-hit-est's identity is matches / length-of-shorter-
    sequence, so a single long outlier can cluster with many short
    legitimate reads while still passing the identity threshold. Using that
    outlier as the draft means downstream alignments of the short reads
    cover only a small fraction of the draft's length (still "mapped", so
    the presence-only eligibility check upstream doesn't catch it), and
    racon/medaka then pass through the unsupported remainder of the draft
    unchanged -- a "polished" consensus that's part real correction, part
    silently-fabricated. Confirmed on a real cluster (docs/cluster_polish_diagnostics.md):
    864nt representative, 98.5% of members ~183nt, aligned reads covering
    ~22% of the draft. Median-length selection keeps the draft representative
    of the cluster's actual reads; ties prefer cd-hit's own pick.
    """
    lengths = sorted(l for _, l, _ in mem)
    n = len(lengths)
    median = lengths[n // 2] if n % 2 else (lengths[n // 2 - 1] + lengths[n // 2]) / 2
    return min(mem, key=lambda x: (abs(x[1] - median), not x[2]))[0]


def extract_reads(gated_fastq, wanted_ids):
    """wanted_ids: set of read ids. Returns {read_id: (h, s, p, q)}."""
    found = {}
    opener = gzip.open if str(gated_fastq).endswith(".gz") else open
    with opener(gated_fastq, "rt") as fh:
        while True:
            h = fh.readline()
            if not h:
                break
            s = fh.readline()
            p = fh.readline()
            q = fh.readline()
            rid = h[1:].split()[0]
            if rid in wanted_ids:
                found[rid] = (h, s, p, q)
    return found


def run(cmd, **kw):
    print("+", " ".join(str(c) for c in cmd), file=sys.stderr)
    subprocess.run(cmd, check=True, **kw)


def per_cluster_align(cluster_ids, draft_seqs, reads_by_cluster, workdir, tag):
    """minimap2 each cluster's reads against ONLY its own draft entry.
    Returns merged SAM header (@SQ lines) + body lines, safe to combine."""
    sq_lines, body_lines = [], []
    for cid in cluster_ids:
        draft_fa = workdir / f"c{cid}_draft_{tag}.fasta"
        draft_fa.write_text(f">cluster_{cid}\n{draft_seqs[cid]}\n")
        reads_fq = workdir / f"c{cid}_reads.fastq"
        if not reads_fq.exists():
            with open(reads_fq, "w") as f:
                for h, s, p, q in reads_by_cluster[cid]:
                    f.write(h + s + p + q)
        sam_out = workdir / f"c{cid}_{tag}.sam"
        # -k8 -w1: default map-ont seeding (k=15) is under-sensitive for
        # amplicons this short (~150-800bp) -- confirmed directly on real
        # reads cd-hit clustered together that minimap2 defaults reported
        # as fully unmapped (see docs/cluster_polish_diagnostics.md).
        # Safe to tighten here specifically: each call has exactly one
        # candidate target (this cluster's own representative), so more
        # sensitive seeding can only recover alignments defaults missed,
        # never introduce a spurious cross-target match.
        run(["minimap2", "-ax", "map-ont", "-k8", "-w1", "--secondary=no",
             str(draft_fa), str(reads_fq)],
            stdout=open(sam_out, "w"), stderr=subprocess.DEVNULL)
        for line in open(sam_out):
            if line.startswith("@SQ"):
                sq_lines.append(line)
            elif not line.startswith("@"):
                body_lines.append(line)
    return sq_lines, body_lines


def write_merged_sam(path, sq_lines, body_lines):
    with open(path, "w") as f:
        f.write("@HD\tVN:1.6\tSO:unsorted\n")
        f.writelines(sq_lines)
        f.write("@PG\tID:minimap2\tPN:minimap2\n")
        f.writelines(body_lines)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--clstr", required=True)
    ap.add_argument("--gated-fastq", required=True)
    ap.add_argument("--min-reads", type=int, required=True)
    ap.add_argument("--subsample", type=int, required=True)
    ap.add_argument("--model", required=True)
    ap.add_argument("--use-gpu", action="store_true")
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--out", required=True)
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--keep-tmp", action="store_true", help="don't delete the working directory (debugging)")
    ap.add_argument("--tmpdir", default=None,
                     help="base dir for scratch files (default: system temp, e.g. /tmp -- "
                          "may be a small tmpfs; pass a real-disk path for large bins)")
    args = ap.parse_args()

    if args.model == "TODO":
        sys.exit("polish.medaka_model is still 'TODO' in config.yaml -- "
                 "resolve the SUP-vs-fast basecalling question before polishing.")

    import random
    random.seed(args.seed)

    members = parse_clstr(args.clstr)
    eligible = {cid: m for cid, m in members.items() if len(m) >= args.min_reads}
    small = {cid: m for cid, m in members.items() if len(m) < args.min_reads}
    print(f"{len(members)} clusters total: {len(eligible)} eligible (>={args.min_reads} reads), "
          f"{len(small)} pass through unpolished", file=sys.stderr)

    # draft/representative read per cluster: median-length member, not
    # cd-hit's own longest-member pick (see median_length_member docstring).
    rep_of = {cid: median_length_member(mem) for cid, mem in members.items()}

    out_records = []  # (header, sequence)

    if args.tmpdir:
        Path(args.tmpdir).mkdir(parents=True, exist_ok=True)
    workdir = Path(tempfile.mkdtemp(prefix="polish_", dir=args.tmpdir))
    try:
        cluster_ids = list(eligible.keys())
        want_reads = {}
        for cid in cluster_ids:
            ids = [r for r, _, _ in eligible[cid]]
            sub = random.sample(ids, min(args.subsample, len(ids)))
            for rid in sub:
                want_reads[rid] = cid

        # one gated-fastq pass covers both the subsampled polishing reads
        # and every cluster's draft sequence (small clusters' pass-through
        # representative included) -- draft sequences now come from the
        # gated reads themselves, not cd-hit's clustered.fasta, since the
        # chosen draft read is often not cd-hit's own representative.
        draft_wanted = set(rep_of.values())
        all_found = extract_reads(args.gated_fastq, draft_wanted | set(want_reads))

        rep_seq = {rid: rec[1].strip() for rid, rec in all_found.items() if rid in draft_wanted}

        reads_by_cluster = {cid: [] for cid in cluster_ids}
        for rid, cid in want_reads.items():
            reads_by_cluster[cid].append(all_found[rid])

        # pass-through for small clusters
        for cid, mem in small.items():
            out_records.append((f">cluster_{cid} unpolished size={len(mem)}", rep_seq[rep_of[cid]]))

        if not eligible:
            with open(args.out, "w") as f:
                for h, s in out_records:
                    f.write(f"{h}\n{s}\n")
            print("No clusters met --min-reads; wrote pass-through only.", file=sys.stderr)
            return

        draft_seqs = {cid: rep_seq[rep_of[cid]] for cid in cluster_ids}

        merged_draft = workdir / "merged_draft.fasta"
        with open(merged_draft, "w") as f:
            for cid in cluster_ids:
                f.write(f">cluster_{cid}\n{draft_seqs[cid]}\n")
        merged_reads = workdir / "merged_reads.fastq"
        with open(merged_reads, "w") as f:
            for cid in cluster_ids:
                for h, s, p, q in reads_by_cluster[cid]:
                    f.write(h + s + p + q)

        sq1, body1 = per_cluster_align(cluster_ids, draft_seqs, reads_by_cluster, workdir, "r1")
        write_merged_sam(workdir / "merged_r1.sam", sq1, body1)

        # cd-hit's identity estimate doesn't guarantee minimap2 will actually
        # align every member read to its own cluster's representative --
        # demote clusters whose REAL (aligned) support falls below min_reads,
        # rather than trusting cd-hit's nominal membership count. Prevents
        # feeding racon/medaka a target with near-zero real evidence (which
        # racon can silently drop from its output rather than error on).
        mapped_count = {cid: 0 for cid in cluster_ids}
        for line in body1:
            f = line.split("\t")
            if f[2] != "*":  # RNAME != unmapped
                mapped_count[f[2].replace("cluster_", "")] += 1

        demoted = [cid for cid in cluster_ids if mapped_count[cid] < args.min_reads]
        if demoted:
            print(f"{len(demoted)} clusters demoted to pass-through: real minimap2 "
                  f"support fell below --min-reads despite cd-hit's cluster size "
                  f"(e.g. cluster {demoted[0]}: {mapped_count[demoted[0]]} of "
                  f"{len(eligible[demoted[0]])} reads actually aligned)", file=sys.stderr)
        for cid in demoted:
            out_records.append((f">cluster_{cid} unpolished size={len(eligible[cid])} "
                                 f"reason=insufficient_real_alignment", draft_seqs[cid]))
        cluster_ids = [cid for cid in cluster_ids if cid not in set(demoted)]
        body1 = [line for line in body1
                 if line.split("\t")[2].replace("cluster_", "") not in set(demoted)]
        sq1 = [line for line in sq1
               if line.split("\t")[1].split(":", 1)[1].replace("cluster_", "") not in set(demoted)]
        write_merged_sam(workdir / "merged_r1.sam", sq1, body1)

        if not cluster_ids:
            with open(args.out, "w") as f:
                for h, s in out_records:
                    f.write(f"{h}\n{s}\n")
            print("All eligible clusters demoted; wrote pass-through only.", file=sys.stderr)
            return

        racon_out = workdir / "racon_polished.fasta"
        run(["racon", str(merged_reads), str(workdir / "merged_r1.sam"), str(merged_draft)],
            stdout=open(racon_out, "w"), stderr=open(workdir / "racon.log", "w"))

        racon_seqs = {}
        cur_id = None
        for line in open(racon_out):
            if line.startswith(">"):
                cur_id = line[1:].split()[0].replace("cluster_", "")
            else:
                racon_seqs[cur_id] = line.strip()

        # racon can still silently drop a target (e.g. a single near-perfect
        # read with nothing left to correct) -- fall back to the round-1
        # draft for anything missing rather than crashing.
        racon_dropped = [cid for cid in cluster_ids if cid not in racon_seqs]
        if racon_dropped:
            print(f"{len(racon_dropped)} clusters dropped by racon; falling back "
                  f"to their pre-racon draft: {racon_dropped}", file=sys.stderr)
            for cid in racon_dropped:
                racon_seqs[cid] = draft_seqs[cid]

        # write a patched draft (with any racon fallbacks applied) so medaka
        # stitch's gap-filling has an entry for every region, not just the
        # ones racon actually returned.
        racon_out_patched = workdir / "racon_polished_patched.fasta"
        with open(racon_out_patched, "w") as f:
            for cid in cluster_ids:
                f.write(f">cluster_{cid}\n{racon_seqs[cid]}\n")

        sq2, body2 = per_cluster_align(cluster_ids, racon_seqs, reads_by_cluster, workdir, "r2")
        merged_r2_sam = workdir / "merged_r2.sam"
        write_merged_sam(merged_r2_sam, sq2, body2)

        sorted_bam = workdir / "merged_r2.sorted.bam"
        run(["samtools", "sort", "-o", str(sorted_bam), str(merged_r2_sam)])
        run(["samtools", "index", str(sorted_bam)])

        import os
        env = os.environ.copy()
        if not args.use_gpu:
            env["CUDA_VISIBLE_DEVICES"] = ""

        hdf_out = workdir / "consensus.hdf"
        run(["medaka", "consensus", str(sorted_bam), str(hdf_out),
             "--model", args.model, "--threads", str(args.threads)], env=env)

        final_out = workdir / "final_polished.fasta"
        run(["medaka", "stitch", str(hdf_out), str(racon_out_patched), str(final_out)], env=env)

        final_seqs = {}
        cur_id = None
        for line in open(final_out):
            if line.startswith(">"):
                cur_id = line[1:].split()[0].replace("cluster_", "")
            else:
                final_seqs[cur_id] = line.strip()

        # defensive: fall back to the (possibly racon-fallback) draft for
        # anything medaka still didn't return, rather than losing a cluster
        # silently.
        medaka_dropped = [cid for cid in cluster_ids if cid not in final_seqs]
        if medaka_dropped:
            print(f"{len(medaka_dropped)} clusters dropped by medaka; falling back "
                  f"to their racon draft: {medaka_dropped}", file=sys.stderr)

        for cid in cluster_ids:
            if cid in final_seqs:
                out_records.append((f">cluster_{cid} polished size={len(eligible[cid])}",
                                     final_seqs[cid]))
            else:
                out_records.append((f">cluster_{cid} unpolished size={len(eligible[cid])} "
                                     f"reason=medaka_dropped", racon_seqs[cid]))

        with open(args.out, "w") as f:
            for h, s in out_records:
                f.write(f"{h}\n{s}\n")
        print(f"Wrote {len(out_records)} sequences to {args.out}", file=sys.stderr)
    finally:
        if args.keep_tmp:
            print(f"--keep-tmp: working directory preserved at {workdir}", file=sys.stderr)
        else:
            shutil.rmtree(workdir, ignore_errors=True)


if __name__ == "__main__":
    main()
