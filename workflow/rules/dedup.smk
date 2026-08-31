# Cross-bin duplicate detection (liberal tier only).
#
# demux_incomplete.py's recovery logic can mislabel real, correctly-
# amplified DNA under the wrong primer's bin name when that primer's
# target motif is a broadly-conserved COI sequence (confirmed on real
# data -- see docs/demux_diagnostics.md). The mislabeled read is still
# real; the risk is DOUBLE-COUNTING -- the same real detection getting
# counted once under its correct bin and again under the mislabeled one,
# inflating apparent richness in the liberal reporting tier.
#
# This flags, it does not relabel or delete -- downstream counting/
# taxonomy work (Phase 3, not yet built) consults the report to exclude
# flagged duplicates. See workflow/scripts/cross_bin_dedup.py for the
# duplicate criterion (identity + two-sided coverage, mirroring the -aL
# lesson from cluster.smk).


rule cross_bin_dedup:
    """Flag *_incomplete-bin OTUs that are likely the same real detection
    as an OTU already captured in a primary bin or another *_incomplete
    bin, for one barcode."""
    input:
        primary=expand("results/otus/{{barcode}}/{amplicon}.fasta", amplicon=AMPLICONS),
        incomplete=expand("results/otus/{{barcode}}/{primer}_incomplete.fasta",
                           primer=INCOMPLETE_PRIMERS),
        script="workflow/scripts/cross_bin_dedup.py",
    output:
        "results/logs/dedup/{barcode}_cross_bin_duplicates.tsv",
    params:
        primary_pairs=lambda wc, input: [f"{amp}:{p}" for amp, p in zip(AMPLICONS, input.primary)],
        incomplete_pairs=lambda wc, input: [f"{primer}_incomplete:{p}"
                                             for primer, p in zip(INCOMPLETE_PRIMERS, input.incomplete)],
        min_identity=config["dedup"]["min_identity"],
        min_coverage=config["dedup"]["min_coverage"],
    log:
        "results/logs/dedup/{barcode}.log",
    conda:
        "../envs/cluster.yaml"
    threads: 4
    shell:
        r"""
        python workflow/scripts/cross_bin_dedup.py \
            --barcode {wildcards.barcode} \
            --primary-otus {params.primary_pairs} \
            --incomplete-otus {params.incomplete_pairs} \
            --min-identity {params.min_identity} \
            --min-coverage {params.min_coverage} \
            --threads {threads} \
            --tmpdir results/.dedup_tmp/{wildcards.barcode} \
            --out {output} \
            > {log} 2>&1
        """
