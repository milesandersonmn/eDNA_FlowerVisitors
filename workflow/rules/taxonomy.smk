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
# rule congener_check:     species calls -> how far behind the nearest
#                          congener is, and whether it occurs in-country
# rule untestable_otus, deep_blast, congener_recheck:  the same check on
#                          deeper hit lists for the calls it could not
#                          test, plus a GBIF country fallback
# rule confidence_tier:    per-OTU high/low flag with reasons
# rule taxon_summary:      per-sample taxa, pooled over all amplicon bins
# rule negative_control_noise_floor:  the negative control's own OTUs -> a
#                          real, measured per-amplicon noise floor (read
#                          support + observed taxa), instead of guessing
#                          config["clustering"]["min_cluster_size"].
# rule decontam:           a real sample's OTUs -> flagged (never silently
#                          dropped) against that floor, by count and by
#                          taxon identity. Deliberately does NOT depend on
#                          gbif_plausibility/samples.tsv country data --
#                          runs off lca_assign's plain taxonomy output, so
#                          it isn't blocked by metadata the way GBIF
#                          checking is.
# rule taxa_table:         joins decontam + lca_assign + gbif_plausibility +
#                          samples.tsv into the final table. Scoped to
#                          AVAILABLE_BARCODES (barcodes with a real
#                          resources/reads/ file on disk), not the full
#                          samples.tsv barcode list -- most rows there are
#                          still placeholders with no actual reads, and
#                          requiring all 90 barcodes present before ANY
#                          output could be produced would make this
#                          impossible to run incrementally.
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
        # .njs is one of the small files makeblastdb always writes -- tracks
        # freshness without needing every .n* index file listed individually.
        db_marker=f"{config['reference_db']}.njs",
    output:
        "results/logs/blast/{barcode}_{amplicon}.tsv",
    params:
        db=config["reference_db"],
        max_hits=config["taxonomy"]["max_hits_per_query"],
        mt_mode=config["taxonomy"]["blast_mt_mode"],
    log:
        "results/logs/blast/{barcode}_{amplicon}.log",
    conda:
        "../envs/blast.yaml"
    threads: config["taxonomy"]["blast_threads"]
    shell:
        r"""
        blastn \
            -query {input.query} \
            -db {params.db} \
            -out {output} \
            -outfmt "6 qseqid sseqid pident qcovhsp" \
            -max_target_seqs {params.max_hits} \
            -num_threads {threads} \
            -mt_mode {params.mt_mode} \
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
        # imported by lca.py for GBIF accepted names
        gbif_module="workflow/scripts/gbif_check.py",
    output:
        "results/taxonomy/{barcode}/{amplicon}.tsv",
    params:
        exclude=",".join(config["taxonomy"]["exclude_accessions"] or []),
        accepted_args=("--accepted-names --gbif-cache-dir results/.gbif_cache"
                       if config["taxonomy"]["gbif_accepted_names"] else ""),
        lca_margin=config["taxonomy"]["lca_margin"],
        species_identity=config["taxonomy"]["species_identity"],
        genus_identity=config["taxonomy"]["genus_identity"],
        family_identity=config["taxonomy"]["family_identity"],
        min_query_coverage=config["taxonomy"]["min_query_coverage"],
        min_partial_coverage=config["taxonomy"]["min_partial_coverage"],
        workers=config["taxonomy"]["ncbi_workers"],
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
            --family-identity {params.family_identity} \
            --min-query-coverage {params.min_query_coverage} \
            --min-partial-coverage {params.min_partial_coverage} \
            --exclude-accessions "{params.exclude}" \
            {params.accepted_args} \
            --workers {params.workers} \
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
    metadata is missing, surface it instead.

    GOTCHA, confirmed the hard way: barcode_71's country was wrongly
    recorded as Madagascar from 2026-09-07 to 2026-10-05 (an unverified
    verbal claim, never written to samples.tsv as checkable fact until it
    was too late) -- every gbif_plausibility run for barcode_71 in that
    window used country=MG instead of the correct DE, producing wrong
    demotions (e.g. Eupithecia distinctaria: 0 occurrence records in MG,
    52 in DE -- the flagship "wrong congener" example was itself an
    artifact of the wrong country, not a real reference-DB gap). Re-run
    gbif_plausibility for barcode_71 after any samples.tsv country
    correction -- blast/lca_assign outputs are unaffected and don't need
    to be redone, only this step depends on country.
    """
    input:
        taxonomy="results/taxonomy/{barcode}/{amplicon}.tsv",
        script="workflow/scripts/gbif_check.py",
    output:
        "results/taxonomy/{barcode}/{amplicon}.gbif.tsv",
    params:
        country=lambda wc: config["country_iso"][samples.loc[wc.barcode, "country"]],
        continent=lambda wc: config["country_continent"][samples.loc[wc.barcode, "country"]],
        min_continent_share=config["gbif"]["min_continent_share"],
    log:
        "results/logs/gbif_plausibility/{barcode}_{amplicon}.log",
    conda:
        "../envs/python.yaml"
    shell:
        r"""
        python workflow/scripts/gbif_check.py \
            --taxonomy-tsv {input.taxonomy} \
            --country {params.country} \
            --continent {params.continent} \
            --min-continent-share {params.min_continent_share} \
            --cache-dir results/.gbif_cache \
            --out {output} \
            > {log} 2>&1
        """


NO_SITE = "N/A"  # samples.tsv country for samples with no collection site


def _has_site(barcode):
    """False only for an explicit "N/A" country (lab-made mock community).
    An empty or unrecognised country is not "no site": it still fails
    loudly at the config["country_iso"] lookup, as gbif_plausibility's
    docstring requires."""
    return samples.loc[barcode, "country"] != NO_SITE


rule congener_check:
    """Flag species-rank calls with congeners close behind in the BLAST
    hits, and whether any of them occurs in the sample's country -- see
    workflow/scripts/congener_check.py for the mock-community evidence
    behind this (small gap = ambiguous, not wrong; geography is what
    separated the mock's two wrong species calls). Flag only. OTUs this
    leaves untestable are searched again with deeper hit lists (rules
    untestable_otus, deep_blast, congener_recheck).
    """
    input:
        blast="results/logs/blast/{barcode}_{amplicon}.tsv",
        # no collection site -> no GBIF range check; take the LCA calls directly
        taxonomy=lambda wc: (f"results/taxonomy/{wc.barcode}/{wc.amplicon}.gbif.tsv"
                             if _has_site(wc.barcode)
                             else f"results/taxonomy/{wc.barcode}/{wc.amplicon}.tsv"),
        script="workflow/scripts/congener_check.py",
        # imported by congener_check.py (GBIF lookups, accepted names)
        gbif_module="workflow/scripts/gbif_check.py",
    output:
        "results/taxonomy/{barcode}/{amplicon}.species.tsv",
    params:
        country_args=lambda wc: (
            ["--country", config["country_iso"][samples.loc[wc.barcode, "country"]]]
            if _has_site(wc.barcode) else []
        ),
        min_query_coverage=config["taxonomy"]["min_query_coverage"],
        min_gap=config["confidence"]["min_congener_gap"],
        # a full hit list ending inside the gap can hide close congeners
        max_hits=config["taxonomy"]["max_hits_per_query"],
        # hits read as lca.py reads them
        exclude=",".join(config["taxonomy"]["exclude_accessions"] or []),
        accepted_args="--accepted-names" if config["taxonomy"]["gbif_accepted_names"] else "",
    log:
        "results/logs/congener_check/{barcode}_{amplicon}.log",
    conda:
        "../envs/python.yaml"
    shell:
        r"""
        python {input.script} \
            --blast-tsv {input.blast} \
            --taxonomy {input.taxonomy} \
            --lineage-cache-dir results/.taxonomy_cache \
            --gbif-cache-dir results/.gbif_cache \
            {params.country_args} \
            --min-query-coverage {params.min_query_coverage} \
            --min-gap {params.min_gap} \
            --max-hits {params.max_hits} \
            --exclude-accessions "{params.exclude}" \
            {params.accepted_args} \
            --out {output} \
            > {log} 2>&1
        """


rule untestable_otus:
    """The OTUs whose species call congener_check left untestable on the
    standard hit list, as queries for rule deep_blast: all of them, and
    separately those with no congener among their hits or a list cut off
    inside the gap (also searched with dc-megablast). See
    workflow/scripts/untestable_otus.py."""
    input:
        species="results/taxonomy/{barcode}/{amplicon}.species.tsv",
        otus="results/otus/{barcode}/{amplicon}.fasta",
        script="workflow/scripts/untestable_otus.py",
        # the label sets are congener_check.py's
        labels_module="workflow/scripts/congener_check.py",
    output:
        all=temp("results/logs/blast_deep/{barcode}_{amplicon}.megablast.fasta"),
        sensitive=temp("results/logs/blast_deep/{barcode}_{amplicon}.dc-megablast.fasta"),
    log:
        "results/logs/untestable_otus/{barcode}_{amplicon}.log",
    conda:
        "../envs/python.yaml"
    shell:
        r"""
        python {input.script} \
            --species {input.species} \
            --otus {input.otus} \
            --out-all {output.all} \
            --out-sensitive {output.sensitive} \
            > {log} 2>&1
        """


rule deep_blast:
    """Search the untestable OTUs again with up to taxonomy.deep_max_hits
    hits, for rule congener_recheck only: the LCA call keeps the standard
    list (workflow/scripts/congener_check.py, "Deeper hit lists").
    megablast, the standard search's task, for all of them; dc-megablast
    as well for those with no congener among their hits or a list cut off
    inside the gap, since its discontiguous seeds reach more distant
    congeners (7 of 41 such OTUs found one only that way in the test).
    Kept gzipped (~5,000 lines per OTU, ~12x smaller); an empty query file
    gives an empty list."""
    input:
        all="results/logs/blast_deep/{barcode}_{amplicon}.megablast.fasta",
        sensitive="results/logs/blast_deep/{barcode}_{amplicon}.dc-megablast.fasta",
        db_marker=f"{config['reference_db']}.njs",
    output:
        megablast="results/logs/blast_deep/{barcode}_{amplicon}.megablast.tsv.gz",
        dc_megablast="results/logs/blast_deep/{barcode}_{amplicon}.dc-megablast.tsv.gz",
    params:
        db=config["reference_db"],
        max_hits=config["taxonomy"]["deep_max_hits"],
        mt_mode=config["taxonomy"]["blast_mt_mode"],
    log:
        "results/logs/blast_deep/{barcode}_{amplicon}.log",
    conda:
        "../envs/blast.yaml"
    threads: config["taxonomy"]["blast_threads"]
    shell:
        r"""
        : > {log}
        search() {{  # query FASTA, blastn task, gzipped output
            if [ -s "$1" ]; then
                blastn -task "$2" -query "$1" -db {params.db} \
                    -outfmt "6 qseqid sseqid pident qcovhsp" \
                    -max_target_seqs {params.max_hits} \
                    -num_threads {threads} -mt_mode {params.mt_mode} \
                    2>> {log} | gzip -c > "$3"
            else
                gzip -c < /dev/null > "$3"
            fi
        }}
        search {input.all} megablast {output.megablast}
        search {input.sensitive} dc-megablast {output.dc_megablast}
        """


rule congener_recheck:
    """Repeat the congener check on the deep hit lists for the OTUs the
    standard list left untestable, then give those still untestable the
    GBIF country fallback (not for samples without a collection site).
    Every other row passes through unchanged. See
    workflow/scripts/congener_check.py, "Deeper hit lists" and "Country
    fallback". Flag only.
    """
    input:
        species="results/taxonomy/{barcode}/{amplicon}.species.tsv",
        deep=["results/logs/blast_deep/{barcode}_{amplicon}.megablast.tsv.gz",
              "results/logs/blast_deep/{barcode}_{amplicon}.dc-megablast.tsv.gz"],
        script="workflow/scripts/congener_check.py",
        gbif_module="workflow/scripts/gbif_check.py",
        # imported to resolve the accessions only the deep lists reach
        lca_module="workflow/scripts/lca.py",
    output:
        "results/taxonomy/{barcode}/{amplicon}.species_deep.tsv",
    params:
        country_args=lambda wc: (
            ["--country", config["country_iso"][samples.loc[wc.barcode, "country"]]]
            if _has_site(wc.barcode) else []
        ),
        min_query_coverage=config["taxonomy"]["min_query_coverage"],
        min_gap=config["confidence"]["min_congener_gap"],
        # the deep lists' length, for the cut-off test
        max_hits=config["taxonomy"]["deep_max_hits"],
        exclude=",".join(config["taxonomy"]["exclude_accessions"] or []),
        accepted_args="--accepted-names" if config["taxonomy"]["gbif_accepted_names"] else "",
        email=config["ncbi"]["email"],
        api_key_args=lambda wc: (
            ["--api-key", config["ncbi"]["api_key"]] if config["ncbi"]["api_key"] else []
        ),
        ncbi_workers=config["taxonomy"]["ncbi_workers"],
        gbif_workers=config["gbif"]["workers"],
    log:
        "results/logs/congener_recheck/{barcode}_{amplicon}.log",
    conda:
        "../envs/python.yaml"
    shell:
        r"""
        python {input.script} --recheck \
            --blast-tsv {input.deep} \
            --taxonomy {input.species} \
            --lineage-cache-dir results/.taxonomy_cache \
            --email {params.email} \
            {params.api_key_args} \
            --ncbi-workers {params.ncbi_workers} \
            --gbif-cache-dir results/.gbif_cache \
            --gbif-workers {params.gbif_workers} \
            {params.country_args} \
            --min-query-coverage {params.min_query_coverage} \
            --min-gap {params.min_gap} \
            --max-hits {params.max_hits} \
            --exclude-accessions "{params.exclude}" \
            {params.accepted_args} \
            --out {output} \
            > {log} 2>&1
        """


rule confidence_tier:
    """Flag (never filter) each OTU's taxon call as high/low confidence,
    for samples with no replicate siblings to check consistency against --
    see workflow/scripts/confidence_tier.py's docstring for the real,
    demonstrated limit this has (can't resolve single-read ambiguity).
    Not a substitute for rule decontam once the negative control is set.
    """
    input:
        clstr="results/otus/{barcode}/{amplicon}.fasta.clstr",
        consensus_clean="results/consensus_clean/{barcode}/{amplicon}.fasta",
        taxonomy="results/taxonomy/{barcode}/{amplicon}.species_deep.tsv",
        script="workflow/scripts/confidence_tier.py",
    output:
        "results/taxonomy/{barcode}/{amplicon}.confidence.tsv",
    params:
        min_reads_high=config["confidence"]["min_reads_high"],
    log:
        "results/logs/confidence_tier/{barcode}_{amplicon}.log",
    conda:
        "../envs/python.yaml"
    shell:
        r"""
        python {input.script} \
            --clstr {input.clstr} \
            --consensus-clean {input.consensus_clean} \
            --taxonomy {input.taxonomy} \
            --min-reads-high {params.min_reads_high} \
            --out {output} \
            > {log} 2>&1
        """


rule taxon_summary:
    """Per-sample taxon table: pool each taxon's OTUs across all amplicon
    bins (primer-pair and single-primer) and re-apply the read floor to the
    pooled total, for taxa with at least one polished OTU. Flags only --
    see workflow/scripts/taxon_summary.py for the mock/barcode_71 evidence
    behind the polished restriction."""
    input:
        confidence=expand("results/taxonomy/{{barcode}}/{amplicon}.confidence.tsv",
                          amplicon=AMPLICONS + [f"{p}_incomplete" for p in INCOMPLETE_PRIMERS]),
        script="workflow/scripts/taxon_summary.py",
    output:
        "results/taxonomy/{barcode}/taxon_summary.tsv",
    params:
        min_reads_high=config["confidence"]["min_reads_high"],
    log:
        "results/logs/taxon_summary/{barcode}.log",
    conda:
        "../envs/python.yaml"
    shell:
        r"""
        python {input.script} \
            --confidence {input.confidence} \
            --min-reads-high {params.min_reads_high} \
            --out {output} \
            > {log} 2>&1
        """


def _negative_control_barcode():
    barcode = config["decontam"]["negative_control_barcode"]
    if not barcode:
        raise WorkflowError(
            "config['decontam']['negative_control_barcode'] is not set -- "
            "decontam needs a real negative-control barcode identified among "
            "the 90 before it can run. See docs/cluster_polish_diagnostics.md."
        )
    return barcode


rule negative_control_noise_floor:
    """Derive one amplicon's noise floor from the negative control's own OTUs.

    Real read-support counts (see workflow/scripts/decontam.py) only became
    available post-chimera-filtering after fixing the header-loss bug in
    chimera_filter (docs/cluster_polish_diagnostics.md) -- this couldn't
    have been built correctly before that fix.
    """
    input:
        clstr=lambda wc: f"results/otus/{_negative_control_barcode()}/{wc.amplicon}.fasta.clstr",
        consensus_clean=lambda wc: f"results/consensus_clean/{_negative_control_barcode()}/{wc.amplicon}.fasta",
        taxonomy=lambda wc: f"results/taxonomy/{_negative_control_barcode()}/{wc.amplicon}.tsv",
        script="workflow/scripts/decontam.py",
    output:
        "results/logs/decontam/{amplicon}_noise_floor.json",
    log:
        "results/logs/decontam/{amplicon}_noise_floor.log",
    conda:
        "../envs/python.yaml"
    shell:
        r"""
        python {input.script} --mode floor \
            --clstr {input.clstr} \
            --consensus-clean {input.consensus_clean} \
            --taxonomy {input.taxonomy} \
            --amplicon {wildcards.amplicon} \
            --negative-control-barcode {config[decontam][negative_control_barcode]} \
            --out {output} \
            > {log} 2>&1
        """


rule decontam:
    """Flag one real sample's OTUs against the negative-control noise floor
    (by read-support count and by taxon identity). Never silently drops --
    downstream taxa_table decides what to do with flagged rows."""
    input:
        clstr="results/otus/{barcode}/{amplicon}.fasta.clstr",
        consensus_clean="results/consensus_clean/{barcode}/{amplicon}.fasta",
        taxonomy="results/taxonomy/{barcode}/{amplicon}.tsv",
        floor="results/logs/decontam/{amplicon}_noise_floor.json",
        script="workflow/scripts/decontam.py",
    output:
        "results/taxonomy_decontam/{barcode}/{amplicon}.tsv",
    log:
        "results/logs/decontam/{barcode}_{amplicon}.log",
    conda:
        "../envs/python.yaml"
    shell:
        r"""
        python {input.script} --mode filter \
            --clstr {input.clstr} \
            --consensus-clean {input.consensus_clean} \
            --taxonomy {input.taxonomy} \
            --floor {input.floor} \
            --out {output} \
            > {log} 2>&1
        """


import glob as _glob

# Only barcodes with a real reads file, not the full samples.tsv list (which
# still has placeholder rows with no data behind them -- see samples.tsv's
# own barcode 71 row vs. 01/02). Lets taxa_table run incrementally as real
# barcodes come in, instead of requiring all 90 present at once.
AVAILABLE_BARCODES = sorted(
    Path(f).name.split(".")[0] for f in _glob.glob("resources/reads/*.fastq.gz")
)
TAXA_TABLE_AMPLICONS = AMPLICONS + [f"{p}_incomplete" for p in INCOMPLETE_PRIMERS]


rule taxa_table:
    """Final per-sample taxon table: decontam + lca_assign + gbif_plausibility
    + samples.tsv, one row per surviving OTU. See workflow/scripts/taxa_table.py.
    """
    input:
        decontam=expand(
            "results/taxonomy_decontam/{barcode}/{amplicon}.tsv",
            barcode=AVAILABLE_BARCODES, amplicon=TAXA_TABLE_AMPLICONS,
        ),
        samples=config["samples"],
        script="workflow/scripts/taxa_table.py",
    output:
        "results/final/taxa_detected.tsv",
    log:
        "results/logs/taxa_table.log",
    conda:
        "../envs/python.yaml"
    shell:
        r"""
        python {input.script} \
            --decontam-tsvs {input.decontam} \
            --samples {input.samples} \
            --out {output} \
            > {log} 2>&1
        """
