# Data catalogue & provenance (Phase 1)

Raw data is archived on LRZ, not in this repo. Record here:

| item | archive path | md5sum | notes |
|------|--------------|--------|-------|
| raw pod5/fast5 | TODO | TODO | does it still exist? |
| demultiplexed fastq (LMU) | TODO | TODO | basecaller model/version? |
| conventional taxon lists | TODO | TODO | per site |
| reference DB build | TODO | TODO | NCBI/BOLD version + date |

Basecalling provenance (also mirrored in config.yaml):
- model / version: TODO
- chemistry: R10.4.1
- kit: SQK-NBD114-96
- "passed" quality filter applied by LMU: TODO

## Reference DB build (2026-09-07)

Source: NCBI `nuccore` via E-utilities (see `resources/build_reference_db.py`).
Scope: Insecta -- matches the primer panel's taxonomic target, not the
sample sites. No geographic restriction at fetch time: this project spans
both German and Madagascar sites, and NCBI's country metadata is too
inconsistent to restrict on reliably -- geographic plausibility is checked
per sample downstream, in `workflow/rules/taxonomy.smk`, not baked into
this database. Barcode-length records only (length-filtered per marker;
mitogenomes/whole genomes excluded). Raw GenBank submissions, not
species-verified the way BOLD's vouchered barcodes are -- known
limitation, revisit if it causes LCA misassignment.

| marker | query | records |
|---|---|---|
| COI | `"Insecta"[Organism] AND (COI[Gene] OR CO1[Gene] OR "cytochrome oxidase subunit 1"[Title] OR "cytochrome c oxidase subunit I"[Title]) AND 200:1000[SLEN]` | 2985063 |
| 16S | `"Insecta"[Organism] AND (16S[Gene] OR "16S ribosomal RNA"[Title]) AND 100:600[SLEN]` | 49214 |
