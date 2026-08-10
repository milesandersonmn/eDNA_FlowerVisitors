# Phase 3 — BLAST against the versioned reference DB, then LCA assignment
# (workflow/scripts/lca.py), synonym resolution (GBIF backbone), range-based
# plausibility flags, and decontamination against the negative control.

# rule blast:        ... -> raw hits
# rule lca_assign:   ... -> OTU -> taxon with confidence (species/genus/family)
# rule decontam:     ... -> flag/remove crosstalk; apply min_cluster_size floor
# rule taxa_table:
#     output: "results/final/taxa_detected.tsv"
