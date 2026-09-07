# Phase 3 — BLAST against the versioned reference DB, then LCA assignment
# (workflow/scripts/lca.py), synonym resolution (GBIF backbone), range-based
# plausibility flags, and decontamination against the negative control.
#
# rule blast:              OTUs (results/otus/) -> raw hits (tabular, coverage-aware)
# rule lca_assign:         hits -> OTU -> taxon with confidence (species/genus/family)
# rule gbif_plausibility:  synonym resolution + range-based plausibility flag,
#                          via the GBIF backbone -- needs the barcode's sample
#                          to have a resolvable "country" in config/samples.tsv
#                          (only barcode 71 does right now; others fail loudly
#                          rather than silently skip the check).
# rule decontam:           NOT YET IMPLEMENTED -- needs a negative-control
#                          barcode identified (config["decontam"]["negative_
#                          control_barcode"], settable independent of
#                          samples.tsv being fully populated) to derive a real
#                          noise floor. Also feeds config["clustering"]
#                          ["min_cluster_size"] (currently null).
# rule taxa_table:         NOT YET IMPLEMENTED -- depends on decontam.
#     output: "results/final/taxa_detected.tsv"
#
# Reference DB scope: Insecta COI+16S from NCBI, no geographic restriction at
# fetch time (see resources/build_reference_db.sh) -- this project spans both
# German and Madagascar sites. Geographic plausibility is instead a per-
# sample downstream check (rule gbif_plausibility below), against that
# sample's actual site -- not a DB-build-time filter.


rule blast:
    """BLAST one amplicon bin's OTUs against the reference DB.

    -max_target_seqs bounds hits per query to a manageable number for the
    LCA margin to work with (config taxonomy.max_hits_per_query) -- large
    enough to see real ties among close species, not so large that a single
    well-represented species' redundant GenBank submissions dominate.
    qcovhsp (query coverage per HSP) is requested so lca.py can apply the
    same coverage-blindness check already used elsewhere in this pipeline
    (clustering.aL, dedup.min_coverage) -- identity alone doesn't catch a
    short, high-identity partial alignment.
    """
    input:
        query="results/otus/{barcode}/{amplicon}.fasta",
        db=config["reference_db"],
    output:
        "results/logs/blast/{barcode}_{amplicon}.tsv",
    params:
        max_hits=config["taxonomy"]["max_hits_per_query"],
    log:
        "results/logs/blast/{barcode}_{amplicon}.log",
    conda:
        "../envs/blast.yaml"
    threads: 4
    shell:
        r"""
        blastn \
            -query {input.query} \
            -db {input.db} \
            -out {output} \
            -outfmt "6 qseqid sseqid pident qcovhsp" \
            -max_target_seqs {params.max_hits} \
            -num_threads {threads} \
            2> {log}
        """


rule lca_assign:
    """Assign each OTU to a taxon via LCA over its within-margin BLAST hits.

    Taxonomy per hit (accession -> taxid -> lineage) is resolved on demand
    against NCBI E-utilities and cached under results/.taxonomy_cache/ --
    shared across all barcodes/amplicons (not per-wildcard) since the same
    reference accessions get hit repeatedly across many OTUs. See
    workflow/scripts/lca.py for the full LCA + identity-ceiling logic.
    """
    input:
        blast="results/logs/blast/{barcode}_{amplicon}.tsv",
        script="workflow/scripts/lca.py",
    output:
        "results/taxonomy/{barcode}/{amplicon}.tsv",
    params:
        lca_margin=config["taxonomy"]["lca_margin"],
        species_identity=config["taxonomy"]["species_identity"],
        genus_identity=config["taxonomy"]["genus_identity"],
        min_query_coverage=config["taxonomy"]["min_query_coverage"],
        email=config["ncbi"]["email"],
        api_key_args=lambda wc: (
            ["--api-key", config["ncbi"]["api_key"]] if config["ncbi"]["api_key"] else []
        ),
    log:
        "results/logs/lca_assign/{barcode}_{amplicon}.log",
    conda:
        "../envs/python.yaml"
    shell:
        r"""
        python workflow/scripts/lca.py \
            --blast-tsv {input.blast} \
            --lca-margin {params.lca_margin} \
            --species-identity {params.species_identity} \
            --genus-identity {params.genus_identity} \
            --min-query-coverage {params.min_query_coverage} \
            --cache-dir results/.taxonomy_cache \
            --email {params.email} \
            {params.api_key_args} \
            --out {output} \
            > {log} 2>&1
        """


rule gbif_plausibility:
    """Synonym-resolve and range-flag one amplicon bin's LCA calls against
    the GBIF backbone, using the barcode's sample country (config/samples.tsv).

    Fails loudly (KeyError, via the samples.loc lookup) if the barcode isn't
    in samples.tsv or its country isn't in config["country_iso"] -- correct
    behavior: don't silently skip the plausibility check just because
    metadata is missing, surface it instead. Only barcode 71 (Madagascar,
    confirmed directly) has a real row right now.
    """
    input:
        taxonomy="results/taxonomy/{barcode}/{amplicon}.tsv",
        script="workflow/scripts/gbif_check.py",
    output:
        "results/taxonomy/{barcode}/{amplicon}.gbif.tsv",
    params:
        country=lambda wc: config["country_iso"][samples.loc[wc.barcode, "country"]],
    log:
        "results/logs/gbif_plausibility/{barcode}_{amplicon}.log",
    conda:
        "../envs/python.yaml"
    shell:
        r"""
        python workflow/scripts/gbif_check.py \
            --taxonomy-tsv {input.taxonomy} \
            --country {params.country} \
            --cache-dir results/.gbif_cache \
            --out {output} \
            > {log} 2>&1
        """
