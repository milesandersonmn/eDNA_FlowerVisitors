# Phase 2.2 — per-amplicon clustering (cd-hit-est).
#
# Deliberately MODERATE identity (config["clustering"]["identity"], ~0.90-0.95),
# not raw-read clustering at high identity: Nanopore reads of the same true
# sequence differ from each other by basecall noise, so a strict identity
# threshold fragments one real taxon into hundreds of tiny clusters (the
# original pipeline's failure mode). Consensuses get re-clustered at
# config["clustering"]["recluster_identity"] (0.99) after polishing, once
# per-cluster noise has been collapsed out (see polish.smk) -- that's the
# stage that should actually resolve species-level identity, not this one.
#
# word_length (cd-hit-est -n) must match identity: 5 @ 0.80, 8-9 @ 0.90-0.95.
# A long word at low identity is what over-split the original decona run.
#
# Validated standalone on barcode_71/ZBJ_CFMRa (config identity 0.93,
# word_length 8): produces both large legitimate clusters and a long
# singleton tail. The singleton fraction isn't obviously a bug -- mean
# read quality in that bin is ~Q20 (~99% per-base accuracy), so basecall
# noise alone shouldn't push same-sequence reads below 0.93 identity;
# more likely genuine rare-taxon diversity and/or pre-chimera-removal
# noise (chimera.smk runs later, on polished consensuses). Left for
# config["clustering"]["min_cluster_size"] to resolve once the Phase-3
# negative control gives a real noise floor -- don't preemptively filter
# singletons here.


rule fastq_to_fasta:
    """cd-hit-est takes FASTA; gated reads are FASTQ."""
    input:
        "results/demux_gated/{barcode}/{amplicon}.fastq.gz",
    output:
        temp("results/clusters/{barcode}/{amplicon}/input.fasta"),
    shell:
        r"""
        zcat {input} | awk 'NR%4==1{{print ">"substr($0,2)}} NR%4==2{{print}}' > {output}
        """


rule cluster:
    """Cluster one amplicon bin's reads at moderate identity."""
    input:
        "results/clusters/{barcode}/{amplicon}/input.fasta",
    output:
        fasta="results/clusters/{barcode}/{amplicon}/clustered.fasta",
        clstr="results/clusters/{barcode}/{amplicon}/clustered.fasta.clstr",
    params:
        identity=config["clustering"]["identity"],
        word_length=config["clustering"]["word_length"],
    log:
        "results/logs/cluster/{barcode}_{amplicon}.log",
    conda:
        "../envs/cluster.yaml"
    threads: 4
    shell:
        r"""
        cd-hit-est \
            -i {input} \
            -o {output.fasta} \
            -c {params.identity} \
            -n {params.word_length} \
            -d 0 \
            -M 0 \
            -T {threads} \
            -r 1 \
            > {log} 2>&1
        """
