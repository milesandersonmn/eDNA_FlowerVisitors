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

## A real LCA bug found and fixed via this dataset

`workflow/scripts/lca.py`'s `rank_ceiling()` returned `None` for any OTU
whose best BLAST hit fell below `taxonomy.genus_identity` (0.97) -- the
module's own docstring says this case should mean "family-or-coarser
only," but `coarser(lca_rank, None)` treats a `None` ceiling as **no
restriction**, not as the most restrictive case. So exactly where the
ceiling is supposed to be tightest, it was imposing no cap at all: any OTU
whose few within-margin hits happened to agree on a species name sailed
through regardless of how low its identity actually was.

Confirmed on this dataset before fixing anything: 253 of 616 OTUs with
best-hit identity *below 97%* were still being called all the way to
species, down to 78.6% identity. Fixed by returning `"family"` instead of
`None` (a real `RANK_ORDER` entry, so `coarser()` actually caps instead of
waiving the restriction). This was live in every barcode processed through
Phase 3 so far, not specific to the mock community -- re-ran `lca_assign`
(cached taxonomy, no new NCBI calls needed) for both the mock community and
barcode_71.

**Effect on this dataset: 79 distinct species/genus-level taxon calls
dropped to 19.** Nearly all of the removed 60 were the implausible,
geographically-nonsensical singleton names (Costa Rican/Asian/African
moth and beetle genera) from low-identity OTUs that should never have
been allowed to claim a species name in the first place.

**Side effect worth being explicit about:** some real species' *weakest*
replicates no longer show up at genus/species level at all, because every
one of their OTUs has fallen below even the genus floor. *Lucanus cervus*
is the clear example -- previously appeared at species level in 9/10
replicates (27 reads total, several OTUs well under 90% identity); now
every one of its OTUs reports as family `Lucanidae` instead, in all
**10/10** replicates, 52 total reads. That's not a lost detection -- it's
the same real signal, now reported at the confidence level the evidence
actually supports. It does mean `replicate_consistency.py`'s species/genus
scope misses it entirely; a family-level-aware pass would be needed to see
it in that table. Noted as a follow-up, not fixed here.

**Also found and fixed in passing:** the flagship "wrong congener"
example from `docs/taxonomy_diagnostics.md` (barcode_71's *Eupithecia
distinctaria*) was partly this same bug, not purely a reference-database
gap as originally written. Re-run with the fix, every one of those OTUs
(97.3-98.6% identity) now correctly resolves to genus `Eupithecia`,
range-plausible in Germany -- no species-level claim, no "wrong congener"
problem. That section of `taxonomy_diagnostics.md` needs updating to
reflect this; the case is resolved, not open.

## Cross-replicate consistency as an internal QC signal

`workflow/scripts/replicate_consistency.py`: a taxon genuinely in the
input should appear across most/all of the 10 replicates, since they all
started from the same material; noise (crosstalk, chimeras,
misassignment) has no reason to be consistent across barcodes that merely
happen to share a flow cell. Standard metabarcoding QC practice (requiring
presence across replicates to retain an OTU), not something invented for
this project.

Re-run on the corrected taxonomy: of 19 distinct taxa, 7 sit at 10/10
replicates with substantial read support (165-1,286 reads) -- *Eupeodes*,
*Catocala sponsa*, *Tabanus*, *Macroglossum*, *Bombus ruderarius*, *Aromia
moschata*, *Lasioglossum*. The rest are almost entirely genus-overflow or
congener-scatter of those same seven real organisms (e.g. bare-genus
`Bombus`/`Aromia`/`Cetonia`/`Megachile` calls, or `Tabanus sapporoenus`/
`Catocala aholibah` species-level scatter), not independent noise. Only
one entry has no connection to anything in the known composition at all --
see *Seladonia leucahenea* below.

## Cross-check against the known composition

Ground truth is now final: 10 bee species (tube labels + PCR verification
notes from a colleague) and 10 non-bee species, the latter confirmed via
`Mock community_HS.xlsx` with full family/genus/species for every row
(superseding earlier partial versions of this sheet that left several
rows at family-only).

**Nailed exactly** (species-level call, strong and consistent):

| species | replicates | reads |
|---|---:|---:|
| *Bombus ruderarius* | 10/10 | 332 |
| *Catocala sponsa* | 10/10 | 452 |
| *Aromia moschata* | 10/10 | 260 |
| *Bombus pascuorum* | 5/10 | 104 |

**Resolved only to family -- real signal, weak reference match, not a
failure.** *Lucanus cervus*: every OTU reports as family `Lucanidae`
(identity range too low for genus, let alone species), but **10/10**
replicates, 52 total reads -- the most consistent signal in the dataset
after the fix, just honestly reported at a coarser rank than the ground
truth's species-level name. Likely a reference-database representation
gap for this specific population/individual, not a detection problem.

**Correctly capped at genus -- a real biological limit, not a failure.**
*Lasioglossum* (two species went in: *calceatum*, *leucozonium*): 10/10
replicates, 165 reads, never resolved past genus even with the ceiling
bug fixed. Checked the actual per-OTU identity values directly: several
hits are **100% identity** and still capped at genus, meaning the LCA
margin -- not the identity ceiling -- is what's holding the call back:
multiple *Lasioglossum* species are genuinely too close in COI to
separate by barcode alone. CLAUDE.md names this exact genus, by name, as
a known shared-barcode case the LCA design was built to handle correctly
(alongside *Drosophila*), before this mock community ever existed to
confirm it.

*Lasioglossum calceatum* itself also surfaces separately at species level
in one replicate (mock09, 7 reads) -- **this is the real tube ingredient
occasionally resolving past the genus cap, not contamination.** Earlier
drafts of this document treated this instance as a third independent
confirmation of *L. calceatum* as a lab contaminant, alongside the
original thesis's negative control and a colleague's lab notes
("taucht überall auf, auch in Negativkontrolle vom LMU run"). That was
wrong: *L. calceatum* (tube `BE0514L`) was a deliberate, confirmed
ingredient of this mock community, so finding it here is expected, not
surprising, and doesn't independently corroborate anything. The
colleague's notes and the original thesis's negative control are still
genuinely informative -- just about *other* runs/contexts, where
*calceatum* has no business being present. That's the basis for treating
it as a contamination risk worth flagging **in the field samples**
specifically, not something this mock community itself demonstrates.

**Likely a specimen mislabeling, not a pipeline or reference-DB issue.**
The ground-truth sheet's row 6 ("snipe fly," Rhagionidae, *Rhagio
scolopaceus*) does not match what the data shows. `Eupeodes` (Syrphidae,
a hoverfly) is the single most abundant, most consistent taxon in the
entire dataset -- 10/10 replicates, 1,286 reads, 99.8% mean identity.
Checked *Rhagio scolopaceus* directly in the raw reads (targeted BLAST
against just the relevant reference records, all 54,890 raw reads): it
does get hits, but only 331 reads at a much weaker 72.9-95.6% identity
range (median 84%), nowhere near *Eupeodes*'s signal. The simplest
explanation is that this tube's specimen was a hoverfly misidentified as
a snipe fly at collection (Hanno's collection, per the colleague's email --
not something sequenced or analyzed here), not a primer or reference-
database problem on our end. Flagging this as a hypothesis about someone
else's specimen identification, not a confirmed fact -- worth raising
with the colleague rather than stating as settled.

**Named now, but still absent from pipeline output -- a different
pattern from the other absences.** *Ochropleura plecta* (the moth row,
previously unnamed): genuinely present in raw reads (4,585 reads, median
89.8% identity, confirmed by targeted BLAST), but produces zero OTUs in
the final output. Unlike the three absences below, this is **not** a
clean primer-mismatch -- 1,738 of 4,585 reads (38%) do carry an intact
primer from the panel. More likely landing under a different
(wrong-congener) name due to a reference-database gap, the same pattern
as *Tabanus*/*Lucanus cervus*, rather than failing to amplify at all.
Not traced to which name it's landing under -- open item.

**Weak or inconsistent, worth flagging rather than averaging away:**

- *Cetonia aurata*: genus-only (`Cetonia`), 1/10, 1 read -- noise-level
  despite being a named target.
- *Andrena wilkella*: 1/10, 1 read -- notable because the colleague's own
  PCR verification notes say this one "worked right away" in isolation.
  The gap between isolated-PCR success and representation in the pooled,
  sequenced mock community points at a pooling/concentration issue for
  this specific tube, not a detection failure in this pipeline.
- *Megachile pilidens*: genus-only (`Megachile`), 1/10, 1 read, weak.

**Completely absent -- investigated directly, not assumed biological:**

*Anthophora plumipes*, *Andrena flavipes*, *Halictus sexcinctus*, and
*Leptoglossus occidentalis* produced zero OTUs in the final output.
Checked the RAW reads directly, before any pipeline processing, by
BLASTing all 54,890 raw reads across all 10 replicates against the
reference database:

| species | raw reads (BLAST-confirmed) | cutadapt verdict |
|---|---:|---|
| *Anthophora plumipes* | 982 | 0/114 tested matched any primer pair |
| *Andrena flavipes* | 205 | 0/205 matched |
| *Leptoglossus occidentalis* | 35 | 0/35 matched |
| *Halictus sexcinctus* | 0 | n/a -- never sequenced at all |

Three of these four are real, present in substantial numbers, confirmed
by direct BLAST identity -- but their reads carry no complete, matchable
copy of any of the 8 configured primer pairs, at any error tolerance this
pipeline uses. Confirmed directly against cutadapt's own `--info-file`
output: every one of these reads gets cutadapt's own `-1` (no adapter
found) verdict. Same mechanism already characterized for `barcode16`
earlier in this project (a different, non-standard primer set used for
that tube's PCR, not present in `config/primers.fasta`).

Not simply a wrong-gene mismatch -- checked the BLAST subject annotation
(gene name, from the reference DB's NCBI header text) directly. Two of
the three hit the right gene almost exclusively: *Anthophora plumipes*
(1,016/1,033 reads COI, 17 16S), *Leptoglossus occidentalis* (34/34 COI).
*Andrena flavipes* is genuinely split, 92 COI vs. 110 16S. For the 110
*Andrena flavipes* 16S-hit reads, checked directly against this project's
actual 16S primer pair (`InsF`/`InsR`): zero of 110 contain even a loose
match, in either orientation, and these reads run 197-277 bp, outside the
`Ins_16S` amplicon's 120-180 bp expected window. Most likely explanation:
these three tubes' PCRs used a different primer combination than the main
panel. Needs the colleague to confirm which primers were actually used
for these three tubes to close out definitively.

*Halictus sexcinctus* is the one genuine true negative in this group --
zero raw reads, consistent with a real pooling/input absence rather than
anything primer- or pipeline-related.

## What this means for calibration

The ceiling fix cleaned up the bulk of the picture (79 taxa to 19), and
that part is real progress: abundance + the (now-correct) identity
ceiling + GBIF plausibility together separate clear noise from clear
signal well for most of this dataset.

But there's an edge the fix doesn't touch, and it's worth being precise
about rather than claiming more than the data supports. Checking every
signal available -- read abundance, best-hit identity, number of hits
within the LCA margin, and presence across more than one amplicon bin
within a barcode -- against the three lowest-abundance real-or-uncertain
calls in this dataset:

| taxon | reads | identity | hits in margin | bins |
|---|---:|---:|---:|---:|
| *Cetonia aurata* (confirmed real ingredient) | 1 | 97.5% | 7 | 1 |
| *Megachile pilidens* (confirmed real ingredient) | 1 | 99.7% | 33 | 1 |
| *Seladonia leucahenea* (not in the known composition) | 1 | 99.3% | 1 | 1 |

Two confirmed real detections and one unconfirmed one are **statistically
indistinguishable** on every signal checked. *Seladonia leucahenea* only
looks suspicious in isolation because CLAUDE.md already names it as a
known alphabetical-tie-adjacent risk, not because any metric here flags
it over the other two. This is the actual, demonstrated limit of trying
to build a field-usable threshold from sequence-level statistics alone:
at the single-read end, there is no abundance/identity/hit-count/bin-count
combination that resolves real-rare-detection from noise-that-happens-to-
look-clean. *Cetonia*/*Megachile* are only known to be real because
independent ground truth says so -- a field sample has no equivalent.

**Built accordingly**: `workflow/scripts/confidence_tier.py` (+ `rule
confidence_tier`) flags rather than filters, for exactly this reason. It
combines read abundance (`config.confidence.min_reads_high`, provisional
default 5 -- not validated against a real negative control, calibrated by
eye against this dataset) with GBIF range plausibility, and marks each
OTU `high`/`low` confidence with a visible reason, never silently
dropping or silently trusting a call. Run against this mock community at
the default floor, it correctly flags all three rows above as `low`
confidence (`below_read_floor`) -- which is the honest outcome: it
doesn't claim to know *Cetonia*/*Megachile* are real and *Seladonia*
isn't, it flags all three as needing independent corroboration, because
none of them can be resolved from this evidence alone.

This is deliberately NOT a substitute for `rule decontam`'s
negative-control-derived noise floor, which measures the real run's
actual crosstalk/contamination rate directly rather than inferring
anything from a differently-prepped mock run. `confidence_tier` is what's
available for an unreplicated field sample *before* that control is
identified -- a visible flag on the genuinely ambiguous cases, not a
threshold pretending to resolve them.

Family-level-only detections (*Lucanus cervus*-style) are a separate,
known gap, but only for `replicate_consistency.py`, which filters to
species/genus and so never sees them. `confidence_tier` does process
every rank, including family -- checked directly: its *Lucanidae* rows
are present, just each individually flagged `below_read_floor`, because
it tiers per-OTU, not per-aggregated-taxon. The 52 reads supporting
*Lucanidae* are real and consistent across all 10 replicates, but spread
across many separate low-count OTUs rather than concentrated in one --
`confidence_tier` currently has no way to see that aggregate picture.
Worth a per-taxon aggregation pass in a future version; noted, not built.

## Open items

- Confirm which primers were actually used for the *Anthophora plumipes*,
  *Andrena flavipes*, and *Leptoglossus occidentalis* tubes.
- Raise the *Eupeodes*/*Rhagio scolopaceus* mismatch with the colleague --
  possible specimen misidentification at collection, not yet confirmed.
- Trace which name *Ochropleura plecta*'s reads are actually landing
  under in the pipeline output (38% carry a real primer, so it's being
  processed, just likely mis-called).
- The reference-database gaps found here (*Lucanus cervus*, possibly
  *Ochropleura plecta*) are additional, concrete, named test cases for
  the pending BOLD integration.
- Extend `replicate_consistency.py` (or a variant) to see family-level
  detections, so a real signal like *Lucanus cervus*'s doesn't go
  invisible just because it's correctly conservative about rank.
- Add a per-taxon aggregation pass to `confidence_tier.py` (or a variant),
  so a real detection spread across several low-count OTUs of the same
  taxon (*Lucanidae*-style) can be recognized in aggregate rather than
  flagged low-confidence OTU by OTU.
- `config.confidence.min_reads_high` (currently 5) is a provisional
  default, calibrated by eye against this dataset, not validated against
  a real negative control -- revisit once one is identified. Note that no
  value here resolves the single-read ambiguity demonstrated above
  (*Cetonia*/*Megachile*/*Seladonia*); it only separates bulk noise from
  bulk signal.
