# Phase 2.2 — consensus + polishing: minimap2 -> racon -> medaka, batched.
#
# One racon call and one medaka call per {barcode}/{amplicon} bin, not per
# cluster -- medaka's per-invocation model-load overhead (~1-2s) makes
# per-cluster calls intractable at the scale here (tens of thousands of
# clusters per bin). Batching safely requires each cluster's reads to be
# aligned ONLY against its own representative before anything is merged --
# cd-hit's clustering is greedy/order-dependent, so letting multiple
# clusters' representatives compete in one minimap2 call lets reads get
# silently reassigned to a neighboring cluster, corrupting both
# consensuses. See workflow/scripts/polish_clusters.py for the full
# reasoning and docs/demux_diagnostics.md-style validation notes.
#
# Clusters below config["polish"]["min_reads"] pass through as their
# unpolished cd-hit representative (tagged, not dropped) -- the real-vs-
# noise call is deferred to Phase 3 (config["clustering"]["min_cluster_size"]).


# Resolve medaka model from THIS barcode's own confirmed basecall model at
# SHELL-EXECUTION time (a bash case, built from config at parse time), not
# via a Snakemake params function evaluated at DAG-build time -- confirmed
# necessary: a params function that reads check_basecall_model's output
# file directly raced ahead of that file actually being regenerated,
# reading stale content from a previous run's older script version. Shell
# execution only happens after all inputs (including basecall_check) are
# already up to date, so this reads the right thing.
_MEDAKA_MODEL_CASE = " ".join(
    f'"{bc}") medaka_model="{mm}" ;;'
    for bc, mm in config["basecalling"]["medaka_model_by_basecall_model"].items()
)


rule polish:
    """Polish one amplicon bin's clusters into consensus sequences."""
    input:
        clstr="results/clusters/{barcode}/{amplicon}/clustered.fasta.clstr",
        gated_fastq="results/demux_gated/{barcode}/{amplicon}.fastq.gz",
        basecall_check="results/logs/basecall_check/{barcode}.ok",
        script="workflow/scripts/polish_clusters.py",
    output:
        "results/consensus/{barcode}/{amplicon}.fasta",
    params:
        min_reads=config["polish"]["min_reads"],
        subsample=config["clustering"]["subsample"],
        model_case=_MEDAKA_MODEL_CASE,
        use_gpu="--use-gpu" if config["polish"]["use_gpu"] else "",
    log:
        "results/logs/polish/{barcode}_{amplicon}.log",
    conda:
        "../envs/cluster.yaml"
    threads: 4
    shell:
        r"""
        basecall_model=$(cat {input.basecall_check})
        case "$basecall_model" in
            {params.model_case}
            *) echo "no medaka model mapped for basecall model: $basecall_model" >&2; exit 1 ;;
        esac

        python workflow/scripts/polish_clusters.py \
            --clstr {input.clstr} \
            --gated-fastq {input.gated_fastq} \
            --min-reads {params.min_reads} \
            --subsample {params.subsample} \
            --model "$medaka_model" \
            {params.use_gpu} \
            --threads {threads} \
            --tmpdir results/.polish_tmp \
            --out {output} \
            > {log} 2>&1
        """
