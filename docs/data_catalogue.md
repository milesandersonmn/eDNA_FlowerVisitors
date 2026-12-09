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

## Negative control: barcode 93 (2026-12-08)

`resources/barcode_93/barcode93.fastq.gz` (md5
`38564bc5fcd138508b1a1f9a553a3949`), the negative control of run
`20250910_DNA_Schaefer_Annalena_69plex`, identified by the user and
received 2026-12-08. 113,691 reads, 27.7 Mb, mean length 243 bp (97% at
150-399 bp). Every read carries run ID
`9da85260-6171-44d9-9bf9-dd393627d51e`, flow cell PBG34089,
`barcode=barcode93` and `dna_r10.4.1_e8.2_400bps_fast@v5.0.0`: the same
run and basecall model as field barcodes 71, 53, 79 and 86, so it
controls those four only, not the mock community or barcode 16 (other
runs).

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
