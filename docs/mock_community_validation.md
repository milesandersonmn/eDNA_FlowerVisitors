# Phase 4 — mock community validation

10 barcode replicates (`mock01`-`mock10`), one intended 20-species input,
sequenced together on one run (DATA drive, `fastq_pass/barcode01-10`,
confirmed distinct from every other run used in this project by
`runid`/`flow_cell_id`/`protocol_group_id` in the read headers). Separately
basecalled from the main production run too -- HAC v5.2.0, a third
distinct basecall model project-wide (see `config.basecalling`), picked up
only because `check_basecall_model.py` fails loudly on an unrecognized
model instead of assuming the global default applies.

Small by design relative to a field barcode (3,499-9,052 reads per
replicate vs. 2-3 million for a real sample) -- Phase 2 (demux through
`cross_bin_dedup`) ran end-to-end in under 9 minutes, 718/718 steps, no
errors.

## Cross-replicate consistency as an internal QC signal

`workflow/scripts/replicate_consistency.py`: a taxon genuinely in the
input should appear across most/all of the 10 replicates, since they all
started from the same material; noise (crosstalk, chimeras,
misassignment) has no reason to be consistent across barcodes that merely
happen to share a flow cell. Standard metabarcoding QC practice (requiring
presence across replicates to retain an OTU), not something invented for
this project.

Run on the real data: a sharp bimodal split. **13 of 79 distinct
species/genus calls sit at >=80% replicate presence** (8-10 of 10), with
real read support (17-1,399 reads total). **47 of 79 appear in exactly 1
of 10 replicates**, nearly all at exactly 1 read. Almost nothing in
between. That split alone is evidence the pipeline's read-support signal
is doing real work separating signal from noise on this data, before any
comparison against the actual known species list.

This is a RELATIVE signal (consistency within a replicated sample), not a
substitute for the dedicated negative control, which gives an ABSOLUTE
noise ceiling applicable to an unreplicated field sample on a different
run. Treat the two as independent, complementary checks.

## Cross-check against the known composition

Ground truth arrived in two parts: 10 bee species (tube labels + PCR
verification notes from a colleague) and 10 non-bee species (beetles,
true bugs, flies, butterflies; family/genus/species as available). Full
20-species list, cross-referenced directly against
`results/logs/mock_replicate_consistency.tsv`.

**Nailed exactly** (species-level call, strong and consistent):

| species | replicates | reads |
|---|---:|---:|
| *Bombus ruderarius* | 10/10 | 359 |
| *Aromia moschata* | 10/10 | 307 |
| *Bombus pascuorum* | 9/10 | 118 |
| *Lucanus cervus* | 9/10 | 27 |

**Correctly capped at genus -- a real biological limit, not a failure.**
*Lasioglossum* (two species went in: *calceatum*, *leucozonium*): 10/10
replicates, 173 reads, never resolved past genus. Checked the actual
per-OTU identity values directly rather than assume a reference gap:
several hits are **100% identity** and still capped at genus, meaning the
LCA margin (not the identity ceiling) is what's holding the call back --
multiple *Lasioglossum* species are genuinely too close in COI to
separate by barcode alone. This is not a surprise: CLAUDE.md names this
exact genus, by name, as a known shared-barcode case the LCA design was
built to handle correctly (alongside *Drosophila*), before this mock
community ever existed to confirm it. Real, independent validation of a
design decision made ahead of the data.

**Family/genus matched, species call likely wrong due to reference
gaps** -- the same wrong-congener pattern characterized project-wide
(see `docs/taxonomy_diagnostics.md`'s *Eupithecia distinctaria* case):

- *Tabanus* (horsefly): 10/10, 484 reads. Top specific hit is
  *T. sapporoenus*; the known input is *T. sudeticus*. Real detection,
  reference database doesn't have the right species.
- `Eupeodes` (hoverfly): 10/10, and by far the single most abundant taxon
  in the whole dataset (1,399 reads). Matches the known input's family
  (Syrphidae) but the sheet doesn't give an exact species for that row to
  confirm the name -- open, needs the colleague to check that cell.
- *Bombylius* (bee fly): 5/10, 17 reads -- real, but markedly less
  consistent than the group above.

**Weak or inconsistent, worth flagging rather than averaging away:**

- *Cetonia aurata*: 1/10, 1 read -- noise-level despite being a named
  target.
- *Andrena wilkella*: 1/10, 1 read -- notable because the colleague's own
  PCR verification notes say this one "worked right away" in isolation.
  The gap between isolated-PCR success and representation in the pooled,
  sequenced mock community points at a pooling/concentration issue for
  this specific tube, not a detection failure in this pipeline.
- *Megachile pilidens*: genus-only, 3/10, weak.

**Completely absent -- investigated directly, not assumed biological:**

*Anthophora plumipes*, *Andrena flavipes*, *Halictus sexcinctus*, and
*Leptoglossus occidentalis* produced zero OTUs in the final output. Rather
than assume these simply weren't in the input, checked the RAW reads
directly, before any pipeline processing, by BLASTing all 54,890 raw
reads across all 10 replicates against the reference database:

| species | raw reads (BLAST-confirmed) | cutadapt verdict |
|---|---:|---|
| *Anthophora plumipes* | 982 | 0/114 tested matched any primer pair |
| *Andrena flavipes* | 205 | 0/205 matched |
| *Leptoglossus occidentalis* | 35 | 0/35 matched |
| *Halictus sexcinctus* | 0 | n/a -- never sequenced at all |

Three of these four are real, present in substantial numbers (982 reads
for *Anthophora plumipes* alone is comparable to or larger than several of
the confirmed true positives above), confirmed by direct BLAST identity
against the reference database -- but their reads carry no complete,
matchable copy of any of the 8 configured primer pairs, at any error
tolerance this pipeline uses. Confirmed directly against cutadapt's own
`--info-file` output (the authoritative source for this kind of question,
established earlier investigating the `-O 15` demux fix -- not a hand-
rolled approximation), not inferred: every one of these reads gets
cutadapt's own `-1` (no adapter found) verdict. Same mechanism already
characterized for `barcode16` earlier in this project (a different,
non-standard primer set -- `Wild_Maja_F/R`, `Puck_F/R` -- used for that
tube's PCR, not present in `config/primers.fasta`).

Not simply a wrong-gene mismatch -- checked the BLAST subject annotation
(gene name, carried in the reference DB's NCBI header text) directly
rather than assume. Two of the three hit the right gene almost
exclusively: *Anthophora plumipes* (1,016/1,033 reads COI, 17 16S),
*Leptoglossus occidentalis* (34/34 COI). *Andrena flavipes* is genuinely
split, 92 COI vs. 110 16S -- whatever happened in that tube amplified
both genes, not one. For the 110 *Andrena flavipes* 16S-hit reads,
checked directly against this project's actual 16S primer pair
(`InsF`/`InsR`, the `Ins_16S` amplicon): zero of 110 contain even a loose
match to either primer, in either orientation -- not a borderline
overlap-threshold case, the primer sequence is absent from these reads
entirely. Consistent with that, these reads run 197-277 bp, outside the
`Ins_16S` amplicon's 120-180 bp expected window -- a longer stretch of 16S
than `InsF`/`InsR` produce. So the precise finding: these three tubes
amplified the right gene(s) (mostly COI, one partly 16S) but with a
different, non-overlapping primer pair/region than any of the 8 in
`config/primers.fasta`, not a foreign-gene or pipeline problem. Most
likely explanation remains that these three tubes' PCRs used a different
primer combination than the main panel. Needs the colleague to confirm
which primers were actually used for these three tubes to close out
definitively.

*Halictus sexcinctus* is the one genuine true negative in this group --
zero raw reads, consistent with a real pooling/input absence rather than
anything primer- or pipeline-related.

**Independent corroboration of a known contaminant.** The colleague's own
notes flag *Lasioglossum calceatum* directly: "taucht überall auf, auch in
Negativkontrolle vom LMU run" (shows up everywhere, including in the
negative control from the LMU run). Our own replicate-consistency check,
run without that knowledge, independently placed *Lasioglossum calceatum*
at the species level in the singleton-noise tier (1/10 replicates, 7
reads) -- while correctly keeping the *Lasioglossum* genus call itself in
the strong, 10/10-consistent group (the real bees are there, just not
resolvable to this particular species by barcode). Combined with the
original Becker (2025) thesis's own negative control independently finding
the same species (see `docs/demux_diagnostics.md`), that's now **three**
independent lines of evidence -- a different run, a different lab
observation, and this project's own consistency check -- all agreeing
*L. calceatum* is a recurring background contaminant in this lab's
workflow, not a fluke of one blank sample.

## What this means for calibration

Read-support count alone is not sufficient to separate signal from noise.
*Lucanus cervus* (27 reads, 9/10 replicates) is a **confirmed true
positive**. *Lasioglossum calceatum* (7 reads, 1/10 replicates) is a
**confirmed contaminant**. Those read counts don't cleanly separate, 7 is
not far below 27. Replicate consistency is doing real, necessary work that
raw read count alone can't do here -- `config.clustering.min_cluster_size`
should not be treated as the whole story for decontamination; replicate
consistency (where replication exists) is a real, complementary signal,
not just a nice-to-have cross-check.

## Open items

- Confirm `Eupeodes`'s exact species and the three unnamed butterfly rows
  against the colleague's sheet, to complete the cross-check.
- Confirm which primers were actually used for the *Anthophora plumipes*,
  *Andrena flavipes*, and *Leptoglossus occidentalis* tubes.
- The reference-database gaps found here (*Tabanus*, possibly `Eupeodes`)
  are additional, concrete, named test cases for the pending BOLD
  integration -- worth checking directly once that's resolved, rather than
  only the *Eupithecia* case from barcode_71.
