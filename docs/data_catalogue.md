# Data catalogue & provenance (Phase 1)

Raw data is archived on LRZ, not in this repo. Record here:

| item | archive path | md5sum | notes |
|------|--------------|--------|-------|
| raw pod5/fast5 | TODO | TODO | does it still exist? |
| demultiplexed fastq (LMU) | TODO | TODO | basecaller model/version? |
| conventional taxon lists | TODO | TODO | per site |
| reference DB build | GitHub release `reference-db-2026-09-07` (`coi_16s.tar.gz`); workstation `resources/reference_db/` | `64996e772c800114da54a62fced8e37e` (`coi_16s.fasta`); sha256 of every file in `resources/reference_db.sha256` | NCBI only, built 2026-09-07, 3,034,268 records; no BOLD (see "Reference DB build") |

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

## Sample metadata sheet (2026-12-11)

`20260909_eDNA_Metadata_Primer.xlsx` (md5
`8d2173d16390695cbf10a80f7e1441d9`), received 2026-12-11; not committed
(it names the collectors). Sheet "Metadata" has one row per extract
(barcode, sample ID, plant, date, location, plot, collector, buffer, PCRs
run); sheet "Primers" lists the primers of each PCR. `config/samples.tsv`
barcodes 25-93 come from it, cross-checked against the thesis (Becker
2025):

- **Main run** (`20250910_DNA_Schaefer_Annalena_69plex`, run ID
  `9da85260-6171-44d9-9bf9-dd393627d51e`): barcodes 25-92 are samples
  AB21-AB89, plus negative control 93: the 69 pooled products the thesis
  sent for sequencing. AB82 has no barcode (brown extract, no PCR bands,
  excluded from sequencing; thesis Figure 11). The run ID of barcodes
  other than 71/53/79/86/93 rests on that count; check it against the
  read headers when their reads arrive (`resources/check_reads.py`).
- **Sites** as the thesis names them (sections 2.1, 3.3); the sheet's
  location and collector columns agree for every row: Southern Madagascar
  AB21-26 (barcodes 25-30), RestPoll (four agroforestry sites, northern
  Germany) AB27-46 (31-50), Freising (bus-stop roofs) AB47-55 (51-59),
  Berchtesgaden AB56-70 (60-74), Summender Acker (Windach) AB71-85
  (75-88), Augsburg AB86-89 (89-92). The sheet has no country column:
  Madagascar for AB21-26 and Germany for the rest follow from the thesis
  and the place names. `location` and `plot` are the sheet's own values.
- **Dates** converted from Excel serials; they match the thesis's sampling
  dates (Berchtesgaden 2025-07-01, Windach 2025-07-13, Freising
  2025-06-19). RestPoll is a range (2025-06-02/2025-06-12).
- **primer_set** lists the PCRs run, as in the sheet: `16S` (Ins_F/Ins_R:
  amplicon Ins_16S); `COI_multiplex`, the "Freising Primer Set" (LCO1490,
  HCO2198, Hym-COI-F, Lep-R1, ZBJ-ArtF1c, mlCOIintR_W, CO1-CFMRa in one
  reaction: amplicons LCO_HCO, LCO_CFMRa, ZBJ_CFMRa, LCO_mlCOIintR,
  ZBJ_mlCOIintR, HymCOI_LepR1); `COI_Hym` (Hym-COI-F/Lep-R1 alone:
  HymCOI_LepR1); `COI_Lep` (Lepi_Luc_F/R: LepiLuc, Madagascar only). Per
  thesis Table 5, LepiLuc went into the sequencing pool of AB23 only.
  Control 93 is not in the sheet; its primer_set assumes the thesis's
  statement that controls were amplified like the samples.
- **Corrected:** "Echinum vulgare" to *Echium vulgare* (AB47-49). Sheet
  error not carried over: *Centaurea cyanus* is filed under Fabaceae (it
  is Asteraceae; no family column in samples.tsv).
- **Other study:** barcodes 31-50 (RestPoll, AB27-AB46) are not analysed
  (decided 2026-12-11), but they were sequenced on the same flow cell, and
  barcode crosstalk runs between every sample of a run. Since 2026-12-21
  they are processed as crosstalk sources only: their `sample_type` is
  `other_study` (it was `skip=yes`, which also kept them out of rule
  `decontam`), so `decontam` counts them among each sample's run mates,
  while the final table, which takes field samples only, leaves them out.
  69 barcodes are processed; the results cover the 48 field samples,
  checked against control 93.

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

The BLAST database built from them (`coi_16s`) holds 3,034,268 records;
md5 of `coi_16s.fasta`: `64996e772c800114da54a62fced8e37e`, sha256 of
every file in `resources/reference_db.sha256`. This build is the reference
for the whole production run: don't rebuild it (a new build fetches a
newer NCBI snapshot than the one the pipeline was validated against). It
is published as `coi_16s.tar.gz` (512 MB, made by
`resources/package_reference_db.sh`) in the GitHub release
`reference-db-2026-09-07`; `resources/fetch_reference_db.sh` downloads it
and checks every file.

BOLD was considered as an addition and not added (decided 2026-12-21).
Its public data hold roughly 12 million insect records against the 3.0
million here, and BLAST time grows with database size, so BLAST (about a
quarter of the run's compute) could have become several times slower.
The gain was uncertain: 1,438,327 of the records here (47%) are already
specimens of BOLD's home institute (CBG, Guelph; voucher codes BIOUG...)
submitted to GenBank. Code to add BOLD (`resources/build_bold_db.sh` and
a lineage table for `lca.py`) is on the branch `bold-reference`, tested
on a synthetic data package only.
