# Phase 2.3 — chimera removal on polished consensuses (vsearch --uchime_denovo).
# Runs post-clustering, pre-BLAST. Reference-free by default given the sparse
# Madagascar database.

# rule chimera_filter:
#     input:  "results/consensus/{barcode}/{amplicon}.fasta"
#     output: "results/consensus_clean/{barcode}/{amplicon}.fasta"
#     ...
