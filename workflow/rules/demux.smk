# Phase 2.1 — split reads by primer pair with cutadapt.
# Unoriented reads (search both strands), degenerate primers, shared-primer
# pairs resolved on both ends + length. One clean single-locus read set per
# barcode x amplicon.

# rule demux_by_primer:
#     input:  reads="resources/reads/{barcode}.fastq.gz",
#             primers=config["primers"]
#     output: "results/demux/{barcode}/{amplicon}.fastq.gz"
#     ...
