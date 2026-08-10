# Phase 2.2 — consensus + polishing: minimap2 -> racon -> medaka.
# Collapses each cluster of noisy reads to one accurate consensus, then
# re-cluster consensuses at config["clustering"]["recluster_identity"].
# This is what makes the >=99% species threshold meaningful.

# rule polish:
#     input:  "results/clusters/{barcode}/{amplicon}/..."
#     output: "results/consensus/{barcode}/{amplicon}.fasta"
#     ...
