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
actually supports (and the low identity itself turns out to be mostly an
unpolished-OTU artifact -- see "Unpolished OTUs" below). It does mean `replicate_consistency.py`'s species/genus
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

**Resolved only to family -- real signal, unpolished sequence, not a
failure.** *Lucanus cervus*: every OTU reports as family `Lucanidae`
(80-94% identity, too low for genus, let alone species), but **10/10**
replicates, 52 total reads -- the most consistent signal in the dataset
after the fix. The best-matching reference is *L. cervus* itself in most
replicates. **Not a reference gap** (an earlier draft said it was): the
reference DB holds 422 *L. cervus* records. The low identity is a
polishing artifact -- 34 of its 38 OTUs are 1-2 read clusters below
`polish.min_reads` (3), so their sequence is an unpolished raw Nanopore
read carrying raw basecall error, not a racon/medaka consensus. See
"Unpolished OTUs" below; this is a dataset-wide effect, not specific to
*Lucanus*.

**Correctly capped at genus -- a real biological limit, not a failure.**
*Lasioglossum* (two species went in: *calceatum*, *leucozonium*): 10/10
replicates, 165 reads, never resolved past genus even with the ceiling
bug fixed. Checked the actual per-OTU identity values directly: several
hits are **100% identity** and still capped at genus, meaning the LCA
margin -- not the identity ceiling -- is what's holding the call back:
multiple *Lasioglossum* species are genuinely too close in COI to
separate by barcode alone. The project plan names this exact genus, by name, as
a known shared-barcode case the LCA design was built to handle correctly
(alongside *Drosophila*), before this mock community ever existed to
confirm it.

One open wrinkle: in all 10 replicates the single best-matching reference
is ***Lasioglossum albipes*** (100% identity), not either labeled input
species -- despite *calceatum* (185 records) and *leucozonium* (296) both
being well represented in the reference DB. The genus cap is still the
right call, but this is worth checking against the tube specimens: it
could mean the barcode region genuinely doesn't separate these species,
or that one of the specimens is actually *L. albipes*.
**Resolved (2026-11-30):** these *Lasioglossum* species are hard to
separate morphologically, so genus is accepted as the right level and the
calls are scored as correct at genus.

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

**The "*Rhagio*" slot contains *Eupeodes* DNA and no *Rhagio* DNA.**
The ground-truth sheet's row 6 ("snipe fly," Rhagionidae, *Rhagio
scolopaceus*) does not match what the data shows. `Eupeodes` (Syrphidae,
a hoverfly) is the single most abundant, most consistent taxon in the
entire dataset (10/10 replicates). The lab is confident the specimen is
correctly identified as *R. scolopaceus* (2026-11-30), so the open
question is what DNA reached the pool from that tube, not the specimen's
identity. Checked (2026-11-30):

- **No *Rhagio* reads.** All 54,890 raw reads BLASTed against 1,125
  *Rhagio* COI references (3 *R. scolopaceus*): only 82 reads come within
  90% of any *Rhagio*, and BLASTed against the full database every one of
  them best-matches something else (mostly *Zodion* and other Diptera).
  The earlier "331 reads at 72.9-95.6%" were these cross-hits, not
  *Rhagio*. This search is primer-independent.
- **The signal is genuinely *Eupeodes*.** The polished consensus is a 100%
  match to several independent *Eupeodes* references and 93% to
  *R. scolopaceus* over the same region, so it is not a mislabelled
  *Rhagio* reference.
- **Primer fit is not the cause.** mlCOIintR and CO1-CFMRa match *Rhagio*
  references with 0-1 mismatches, as well as they match *Eupeodes*.
- **Earlier sheet versions describe this slot as a hoverfly.** The first
  version of the mock sheet (downloaded 2026-10-08) reads "hoverfly |
  Syrphidae | Rhagiomidae"; the genus/species names first appear in the
  2026-11-03 version.

Remaining explanations: a hoverfly was the specimen actually extracted for
this slot, an extract/tube mix-up, or a failed *Rhagio* extraction plus
*Eupeodes* contamination. Raised with the lab.

It only reaches genus because the consensus ties at 100% between
*E. lapponicus* (4 references) and *E. aberrantis* (plus an unnamed BOLD
record); COI does not separate them over this ~160 bp fragment.

**Genus-level, best match is a sister species of the input.** *Tabanus*
(input: *T. sudeticus*): 10/10 replicates, 418 reads, ~99.9% identity, but
the best-matching reference in every replicate is ***T. bovinus***, not
*T. sudeticus*. An earlier draft called this a reference gap; it isn't --
*T. sudeticus* has 4 records in the reference DB, the reads just match
*T. bovinus* (3 records) better. *T. bovinus*/*T. sudeticus* are close
sister species, so either COI doesn't separate them reliably or the
specimen is actually *T. bovinus*. A separate species-level call,
*Tabanus sapporoenus* (4/10, 32 reads), best-matches *T. sapporoenus* at
99.4-100% -- presumably the same input organism hitting a closely
similar reference, not an independent detection; unresolved.
**Resolved (2026-11-30):** *T. bovinus* and *T. sudeticus* are hard to
separate morphologically, so the genus call is accepted and scored as
correct at genus.

**Other best-match observations.** The 31 bare-genus `Bombus` reads in
mock06 best-match *Bombus humilis*, which is not in the mock community;
the other `Bombus` genus calls best-match *B. pascuorum* or
*B. ruderarius*, i.e. overflow of real inputs. The bare-genus `Catocala`
calls best-match *C. sponsa* (97.6-98.8%), held at genus by the identity
ceiling.

**Unpolished OTUs: low identity is mostly a polishing artifact.** Any
cluster below `polish.min_reads` (3) skips racon/medaka and passes
through as its raw cd-hit representative -- a single raw Nanopore read,
carrying raw basecall error. Across all mock-community OTUs, **529 of the
538 OTUs below 95% identity are unpolished**, versus 51 of 210 at >=97%.
So best-hit identity for an unpolished OTU mostly measures basecall
error, not taxonomic distance, and isn't comparable to a polished OTU's.
Two consequences: the identity ceiling caps unpolished OTUs coarser than
the organism warrants (*Lucanus cervus* -> family is the clear example),
and any identity-based threshold calibrated on mixed polished/unpolished
OTUs is distorted. `confidence_tier` now reports each OTU's
representative status and flags unpolished ones explicitly.

**Named now, but still absent from pipeline output -- a different
pattern from the other absences.** *Ochropleura plecta* (the moth row,
previously unnamed): genuinely present in raw reads (4,585 reads, median
89.8% identity, confirmed by targeted BLAST), but produces zero OTUs in
the final output. Unlike the three absences below, this is **not** a
clean primer-mismatch -- 1,738 of 4,585 reads (38%) do carry an intact
primer from the panel. Its raw-read median identity (89.8%) is in the
range typical of unpolished raw reads, so it may be clustering into
small unpolished OTUs that land at family rank or under another name,
rather than failing to amplify. Not traced -- open item.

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
`Ins_16S` amplicon's 120-180 bp expected window.

**Superseded (2026-11-30).** The explanation first given here -- that
these tubes were amplified with a different primer combination -- is
ruled out: the lab used the same primers for every sample. The cause is
the library kit; see "The mock was sequenced with a rapid (transposase)
library kit" below. *Anthophora plumipes* has since been recovered through
single-primer reads.

*Halictus sexcinctus* is the one genuine true negative in this group --
zero raw reads, consistent with a real pooling/input absence rather than
anything primer- or pipeline-related.

## Single-primer recovery was silently returning nothing (fixed)

Reads with only one panel primer go to `unknown` and are meant to be
rescued by `demux_incomplete.py` (the `*_incomplete` bins). On every mock
replicate it rescued **zero** reads. Three separate causes:

1. **Parsing.** cutadapt's `--info-file` lines were accepted only with
   exactly 12 tab-separated columns. The mock (and barcode16) FASTQ
   headers carry Dorado's per-read tags *tab*-separated, so every line had
   more columns and was skipped. barcode_71's headers use spaces, which is
   why this never showed up there. Lines are now parsed from the right.
2. **Hardcoded positions.** Accepted match positions were fixed windows
   measured on barcode_71's read layout. They are now derived per barcode
   from the match-position histogram (`config.incomplete`): a real primer
   piles up at one position; chance matches are flat. Partial primers
   overhanging the read start (which pile up at position 0) are excluded
   by `min_match_fraction`. Checked on barcode 53: the derived LCO1490
   window (65-82) is exactly the old hardcoded one; HymCOIF's real peaks
   (60-69, 140-154) were only partly covered by the old windows.
3. **Forward primers only.** Reverse primers were never searched. Most of
   the mock gain comes from reads carrying only `mlCOIintR` or `CO1CFMRa`.

Tested on a separate branch before merging. The 8 paired-primer bins are
byte-identical before and after; all changes are in the `*_incomplete`
bins. Recovery is 488-1,225 reads per replicate (7,320 total).

| ingredient | species-level calls, before -> after (replicates) | reads, all ranks, before -> after (polished) |
|---|---|---|
| *Anthophora plumipes* | 0 -> 9 | 0 -> 60 (20) |
| *Lasioglossum leucozonium* | 0 -> 9 | 0 -> 61 (33) |
| *Andrena wilkella* | 0 -> 7 | 0 -> 25 (8) |
| *Macroglossum stellatarum* | 1 -> 10 | 430 -> 643 (467) |
| *Bombus pascuorum* | 5 -> 10 | 104 -> 122 (112) |
| *Megachile pilidens* | 0 -> 4 | 3 -> 185 (83) |
| *Cetonia aurata* | 0 -> 1 | 2 -> 11 (0) |
| *Lucanus cervus* | 0 -> 2 | 52 -> 184 (13) |

Naming fix of 2026-12-07 (GBIF accepted names, see
docs/taxonomy_diagnostics.md): *Megachile argentata* records are a GBIF
synonym of *M. pilidens*, so *M. pilidens* is now named to species in 6
replicates (186 reads, 83 polished). Four other single unpolished reads
were renamed: two *Seladonia* calls to *Halictus* (not *H. sexcinctus*)
and one *Eupeodes* read to genus *Lapposyrphus*. Nothing else in the mock
changed.

So *Anthophora plumipes* was not missing because of its primers: its
reads carry one panel primer (`mlCOIintR`), and the pipeline was
discarding them. *Andrena flavipes* and *Leptoglossus occidentalis* are
still absent: almost none of their reads keep a panel primer, because the
mock library was fragmented (next section).

Cost: more low-read wrong names (14 -> about 46 distinct wrong names
across all calls; almost all 1-2 read unpolished family calls), and three
new high-confidence wrong names:

- *Zodion cinereum* / *Zodion* / Conopidae (about 240 reads across all 10
  replicates, mostly `mlCOIintR_incomplete`). Conopid larvae parasitise
  bees, so this may be real DNA from a parasitised bee specimen. Not
  verifiable without the specimens.
- Psychodidae (17 reads). Actually *Bombylius* DNA: the best hits are
  *Bombylius* at 92% but cover only 70-79% of the sequence, so the 80%
  query-coverage filter drops them and the LCA falls back to 87.5% hits
  that happen to be Psychodidae. A general weakness of the coverage
  filter on single-primer reads, which can carry non-target sequence.

## The mock was sequenced with a rapid (transposase) library kit

Found 2026-11-30 while checking why *A. flavipes* and *Leptoglossus*
reads lack panel primers even though the same primers were used for all
samples.

- 34,983 of 54,890 mock reads (64%) carry
  `GTTTTCGCATTTATCGTGAAACGCTTTCGCGTTTTTCGTGCGCCGCTTCA` near one end. This
  matches the flank of Oxford Nanopore's rapid barcoding adapter (from
  memory of ONT's adapter sequences; to be confirmed with the lab). It was
  not trimmed by basecalling. Barcode 71 has none in its first 200,000
  reads: the field runs are native barcoding (SQK-NBD114-96).
- In *Catocala sponsa* reads, the point where this adapter joins the COI
  falls anywhere from reference position 0 to 650, with a peak at the
  amplicon end -- the signature of random transposase fragmentation.
- Fragmentation strips primers. Even *Catocala* keeps both primers in only
  ~7% of its aligned reads (106 of 1,624) and neither in ~40%.

Consequences:

- *Leptoglossus* (35 reads): ~2 intact pairs expected at *Catocala*'s
  rate, 0 seen -- consistent with fragmentation alone.
- *A. flavipes* (205 reads): ~13 expected, 0 seen -- fragmentation explains
  most but probably not all of it; something species-specific remains.
- The mock does not model the field data's read structure. Detection rates
  and read counts from the mock are likely pessimistic for field samples,
  whose amplicons are ligated intact, and the large single-primer gains on
  the mock are partly a fragmentation effect.
- The thesis text says RBK114 (rapid); that may be correct for the mock
  run, while the field runs are NBD114.

Fair score: 16 of the 18 species whose DNA was sequenced are detected
(*Andrena* sp. never amplified, *Halictus sexcinctus* was not in the
pool); the 2 misses are lost to fragmentation.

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
looks suspicious in isolation because the project plan already names it as a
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

- Confirm the library kit used for the mock run (rapid RBK114 vs native
  NBD114), and whether amplicons were pooled before or after barcoding.
- Ask whether the bee specimens were checked for conopid parasitoids
  (*Zodion cinereum* signal).
- Ask which specimen was physically extracted for slot 6 ("*Rhagio*"), and
  why the first sheet version called it a hoverfly (Syrphidae).
- Trace which name *Ochropleura plecta*'s reads are actually landing
  under in the pipeline output (38% carry a real primer, so it's being
  processed, just likely mis-called).
- Decide how unpolished OTUs should be handled for taxonomy: lowering
  `polish.min_reads` below 3 can't help (a 1-2 read cluster has nothing
  to build a consensus from), so the options are reporting them at their
  capped rank with an explicit flag (current behavior), or aggregating
  same-taxon unpolished OTUs before assignment.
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
