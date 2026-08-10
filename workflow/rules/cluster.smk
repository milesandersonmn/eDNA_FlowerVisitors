# Phase 2.2 — per-amplicon clustering (cd-hit via decona or direct).
# Length window from config["amplicons"][amplicon]; identity + word_length
# from config["clustering"]. Cluster at moderate identity here; re-cluster
# consensuses at high identity after polishing (see polish.smk).

# rule cluster:
#     input:  "results/demux/{barcode}/{amplicon}.fastq.gz"
#     output: "results/clusters/{barcode}/{amplicon}/..."
#     ...
