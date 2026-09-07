# Phase 2.3 — chimera removal on polished consensuses (vsearch --uchime_denovo).
# Runs post-clustering, pre-BLAST. Reference-free by default given the sparse
# Madagascar database.
#
# Placement is deliberate: on POLISHED consensuses (results/consensus/), not
# raw reads, and BEFORE the 0.99 recluster stage.
# - Raw ~1%-error Nanopore reads would give de novo chimera detection tons of
#   spurious apparent recombination breakpoints from basecall noise alone --
#   uchime_denovo needs the noise-reduced sequences polishing already
#   produces to be reliable.
# - Catching chimeras before recluster stops a chimeric sequence from
#   influencing OTU formation (cluster boundaries, representative picks) --
#   the same class of problem -aL and -g 1 already fixed for a different
#   cause (see docs/cluster_polish_diagnostics.md). Recluster's own merge
#   rate is small (0.1-2.1% for most bins), so there's no real efficiency
#   argument for running this after recluster instead.


rule chimera_filter:
    """Remove de novo chimeras from one amplicon bin's polished consensuses.

    Headers carry a `;size=N` tag added here (not by polish_clusters.py, to
    avoid triggering another polish re-run) from the `size=N` read-support
    count each header already has. --sizein lets vsearch use that when
    judging which of two candidate parents is more likely real vs. which
    sequence is the (typically less-abundant) chimeric recombinant.

    vsearch's own FASTA writer silently drops everything in the header after
    the ";size=N" tag it was given -- confirmed directly (see
    docs/cluster_polish_diagnostics.md): ">cluster_1;size=9 polished size=9"
    in becomes ">cluster_1;size=9" out. A plain strip-the-tag cleanup step
    (the original approach here) therefore lost every OTU's polished/
    unpolished status and read-support count, repo-wide, undetected because
    chimera-detection correctness was validated but header survival wasn't.
    workflow/scripts/restore_chimera_headers.py rebuilds the full header by
    joining vsearch's output back against the pre-vsearch input on cluster
    ID (which DOES survive intact) instead of relying on vsearch to pass
    description text through.
    """
    input:
        consensus="results/consensus/{barcode}/{amplicon}.fasta",
        script="workflow/scripts/restore_chimera_headers.py",
    output:
        clean="results/consensus_clean/{barcode}/{amplicon}.fasta",
        chimeras="results/consensus_clean/{barcode}/{amplicon}.chimeras.fasta",
        report="results/logs/chimera/{barcode}_{amplicon}.uchimeout.tsv",
    log:
        "results/logs/chimera/{barcode}_{amplicon}.log",
    conda:
        "../envs/cluster.yaml"
    threads: 4
    shell:
        r"""
        outdir=$(dirname {output.clean})
        tagged="$outdir/{wildcards.amplicon}.sizetagged.fasta.tmp"
        nonchim="$outdir/{wildcards.amplicon}.nonchimeras.fasta.tmp"
        chim="$outdir/{wildcards.amplicon}.chimeras.fasta.tmp"

        sed -E '/^>/{{s/^(>[^ ]+)( .*size=([0-9]+).*)$/\1;size=\3\2/}}' {input.consensus} > "$tagged"

        vsearch --uchime_denovo "$tagged" \
            --sizein \
            --nonchimeras "$nonchim" \
            --chimeras "$chim" \
            --uchimeout {output.report} \
            --threads {threads} \
            > {log} 2>&1

        python {input.script} --original {input.consensus} --stripped "$nonchim" --out {output.clean} >> {log} 2>&1
        python {input.script} --original {input.consensus} --stripped "$chim" --out {output.chimeras} >> {log} 2>&1
        rm -f "$tagged" "$nonchim" "$chim"
        """
