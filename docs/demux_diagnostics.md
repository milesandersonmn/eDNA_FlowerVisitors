# Demux/primer diagnostics (Phase 2.1)

Standalone validation of `demux_by_primer` + `length_gate` against one real
barcode (`barcode_71`, ~2.0M reads, Nanopore native barcoding kit
SQK-NBD114-96) before trusting the rule on the full run. Kept here because
the findings are methodological, not barcode-specific — they generalize to
any multiplex-PCR eDNA design using overlapping/nested degenerate primers,
which is the point of documenting them.

## Bugs found and fixed

1. **`--discard-untrimmed` silently emptied the `unknown` QC bin.** cutadapt
   only writes non-matching reads to the `unknown` output file when untrimmed
   reads are *kept*; combined with `--discard-untrimmed` they were dropped
   before ever reaching it. Removed the flag.
2. **Length-gate windows were calibrated in the wrong reference frame.**
   `config["amplicons"]` windows were sized off full PCR-product length
   (primer-inclusive, as quoted in primer literature), but the gate runs on
   cutadapt's already primer-trimmed output. Every window was too high,
   rejecting 87-99.9% of genuinely matched reads. Fixed by shifting each
   window down by that pair's combined primer length; verified against real
   read-length distributions (peaks landed exactly where predicted after the
   shift). One pair (`LCO_HCO`, the full-length Folmer product) needed an
   empirical override instead — its real peak (730-750bp) sat well above the
   naive primer-subtraction estimate (~658bp, the standard Folmer-fragment
   figure). The mechanism for that gap is still unresolved — see "Open
   question" under Primer competition below; it is *not* explained by the
   competitive-suppression finding, which only accounts for `LCO_HCO`'s low
   yield, not the length of the reads that do survive.
3. **`mlCOIintR` primer sequence had a stray extra base.** Our copy read
   `GRGGRTAWACWGTTCAWCCWGTNCCR` (26nt); the source primer table (Becker 2025,
   Table 1, citing Krehenwinkel et al. 2022) has `GRGGRTAWACWGTTCAWCCWGTNCC`
   (25nt, no trailing `R`). Cross-checked all 11 primers against the
   manuscript table; this was the only discrepancy. Fixing it modestly
   improved both bins using this primer (`ZBJ_mlCOIintR` +14,389 clean reads,
   `LCO_mlCOIintR` +1,058) via more accurate competitive re-assignment away
   from neighboring bins, not just more raw matches.

## Read fate, full barcode (1,981,156 reads, post-fixes)

| category | reads | % of total |
|---|---:|---:|
| Matched to one of the 8 intended primer pairs | 1,229,624 | 62.1% |
| Matched an unintended ("off-menu") primer combination | 132,185 | 6.7% |
| No primer match at all | 619,347 | 31.3% |

Of the intended-pair matches, 1,178,263 (95.8%) survive the corrected length
gate. `LCO_HCO` remains low-yield (10-14% survival) for reasons believed
genuine rather than a pipeline defect (see below), not yet independently
confirmed. `LepiLuc`'s low yield has a different, confirmed explanation --
see "LepiLuc in barcode_71: not a real bin" below. It was never a
low-yield *real* bin; every one of its reads is a false positive for this
barcode, so "yield" isn't the right frame for it at all.

## Off-menu primer combinations (mostly reclassified -- see correction below)

With 11 primers pooled in what looked like one multiplex reaction, combinations
never intended by the design looked chemically free to form. We tested all 13
untested forward x reverse COI combinations against the `unknown` bin; four
accounted for the bulk of it:

| combination | reads |
|---|---:|
| LepiLucF x CO1CFMRa | 44,339 |
| HymCOIF x CO1CFMRa | 37,318 |
| HymCOIF x mlCOIintR | 16,098 |
| LepiLucF x mlCOIintR | 13,367 |
| (9 smaller combinations) | 20,981 |
| **Total (originally labeled "off-menu")** | **132,185** |

**Correction, found while re-checking the manuscript's exact PCR protocol
(page 20):** *"For each sample, three PCR products were pooled as follows:
15 µl Hym-COI-F/Lep-R1; 12 µl 'Freising Primer Set', and 3 µl (1:10 diluted)
of Ins_F/Ins_R."* Three genuinely **separate** PCR reactions -- `HymCOIF`/
`LepR1` alone, `InsF`/`InsR` alone, and the true multiplex (`LCO1490`,
`HCO2198`, `ZBJArtF1c`, `mlCOIintR`, `CO1CFMRa` together) -- physically
pooled only *after* amplification finished, for sequencing. Off-menu
annealing and chimera formation both require two primers/templates to be
co-amplifying in the same tube; primers from different original reactions
never had that opportunity. Checking our 13 tested combinations against this
actual structure: only `ZBJArtF1c` x `HCO2198` (6,732 reads) has both
primers genuinely in the same reaction. Every other combination -- including
both largest, `HymCOIF` x `CO1CFMRa` and `LepiLucF` x `CO1CFMRa` -- pairs
primers that were never co-tubed, so they cannot be real off-menu PCR
products or chimeras. Reclassified: most likely spurious/coincidental short-
sequence matches (statistical false positives in an error-tolerant search
run at scale across hundreds of thousands of reads), not evidence of
anything happening during amplification. Revises the read-fate table above
(the true "off-menu" count is ~6,732, not 132,185; the rest reclassify
toward `unknown`/incomplete-extension) -- not re-run here since the
downstream disposition (kept separate, not in primary results) is unchanged
either way.

**Disposition (still holds under the correction):** the genuine off-menu
bin (`ZBJArtF1c`x`HCO2198`) is tracked separately and excluded from the
primary `taxa_detected.tsv` -- no literature-validated length window and no
Phase-4 mock-community calibration exist for it, unlike the 8 intended
pairs. Not built into Snakemake yet (low volume, 6,732 reads, doesn't
currently justify the engineering); can revisit alongside the
incomplete-extension bins below if it becomes relevant.

**The ~390-470bp peak: likely explained -- incomplete extension of the
full-length Folmer product.** No primer *pair* (intended or off-menu)
predicts a product in this range, but that's the wrong thing to search
for. Extracted the 199,837 reads in this window from `unknown` and
searched for single, unpaired *forward* primers (not requiring a reverse
primer match at all): 49.0% (97,954 reads) have a real forward-primer
hit. `LCO1490` (16,991 matches) and `ZBJArtF1c` (43,696 matches) each
show a sharp, tight position cluster at ~69-79bp into the read --
exactly the same position independently confirmed for genuine LCO1490
matches elsewhere in this dataset, and far too tight to be chance
matches from a short degenerate primer (those scatter across the whole
read; see the LCO_HCO diagnostic above). `HymCOIF` and `LepiLucF` show
the same pattern, bimodal rather than single-peaked but still tightly
clustered, not scattered. So a large fraction of this peak is reads with
a real, position-verified forward-primer start and *no* reverse-primer
pairing anywhere in the read at all -- consistent with incomplete PCR
extension (polymerase drop-off before completing a full-length product,
plausible for the longer amplicons under competition each cycle -- see
the LCO_HCO primer-competition finding above) rather than a novel
off-target locus. The length range fits mechanistically too: 390-470bp
sits between the short "rescued" products (where the internal
CFMRa/mlCOIintR primers catch the extending strand around 150-350bp)
and the full ~730-750bp Folmer product -- exactly the intermediate zone
incomplete extension of a long amplicon would be expected to produce.

Not fully closed out: haven't checked whether the recovered fraction
(49%) accounts for the whole peak or whether a residual unexplained
portion remains. Worth revisiting if it matters for interpreting
`LCO_HCO`'s yield specifically.

**Checked the reverse-primer side directly, rather than assuming
absence.** Searched the same 390-470bp reads for reverse primers,
distinguishing real 3'-terminal matches from scattered noise by how many
bases trail after the match (near 0 = genuinely terminal; large =
scattered elsewhere in the read, i.e. spurious):

| reverse primer | mean trailing bases | verdict |
|---|---:|---|
| mlCOIintR | 321 | scattered/spurious (heavily degenerate primer, expected) |
| CO1CFMRa | 201 | mostly scattered |
| LepR1 | 103 (median 0) | mixed |
| HCO2198 | 6 (median 0) | genuinely 3'-terminal |

`HCO2198` is real in most of its 8,567 matches. Checked whether it
co-occurs with a real `LCO1490` start in the *same* reads: 1,480 reads
have both. But those reads are only 390-470bp -- much shorter than the
true `LCO1490`-to-`HCO2198` span (~730-750bp) -- so this isn't complete
Folmer product our demux missed (the spacing is wrong for that). More
likely explanation: PCR chimeras, joining an `LCO1490`-primed start from
one template onto an `HCO2198`-like end at the wrong distance -- an
expected artifact of 45-cycle multiplex PCR that this project already
plans to filter (chimera removal, Phase 2.3), not a demux detection
gap. Doesn't change the main conclusion: the bulk of the peak (~9,481
of the LCO1490-positive reads, those with *no* real HCO2198-terminal
match) remains best explained by genuine incomplete extension.

## Incomplete-extension recovery pipeline (built and validated)

Initial instinct was to leave incomplete-extension reads out of the
pipeline entirely -- no defined product-length window (the 3' end is
wherever extension stopped, not primer-defined), so no length gate and
no calibration path the way the 8 intended pairs have. Reconsidered:
that argument assumed there was no other way to separate real signal
from noise, but there is -- clustering itself is validation. Thousands
of independent reads sharing a real, position-verified forward primer
converging into large, internally-consistent clusters is strong
evidence they're genuine sequence, not noise; spurious matches wouldn't
reproducibly agree with each other at that scale. The existing
`polish_clusters.py` real-alignment eligibility check (see
`docs/cluster_polish_diagnostics.md`) already strips out anything that
doesn't hold up, with no new logic needed.

**Implementation** (`workflow/scripts/demux_incomplete.py`, rule
`demux_incomplete` in `demux.smk`): for each of the 4 forward primers
with a confirmed real signal (`LCO1490`, `ZBJArtF1c`, `HymCOIF`,
`LepiLucF`), search `unknown` for single (non-linked) matches, keep only
those falling in that primer's empirically-derived position window
(`LCO1490`/`ZBJArtF1c`: 65-82bp; `HymCOIF`: 43-52 or 125-138bp;
`LepiLucF`: 13-21 or 95-105bp -- windows re-derived on a broad
60,000-read sample of the *whole* `unknown` bin, not just the 390-470bp
peak used to first find the signal). `HymCOIF`/`LepiLucF`'s bimodal
windows are consistent with them coming from a separate PCR reaction
with a different residual offset than the main multiplex (see the
off-menu correction above) -- accepted both clusters rather than
guessing which is "more real," since the downstream real-alignment
check provides a second filter regardless. Trims the primer and
everything before it (matching cutadapt's own 5'-adapter convention) and
applies a loose sanity bound (100-850bp) but no fixed target window.
Writes straight to `results/demux_gated/` -- no separate length-gate
step -- so `cluster` and `polish` pick these bins up unmodified, since
both key on generic `{barcode}/{amplicon}` wildcards.

**Result — real signal recovered:** 207,243 of 751,532 `unknown` reads
(27.6%) have a position-verified forward primer. After clustering and
polishing:

| bin | reads in | polished clusters | top 3 cluster sizes |
|---|---:|---:|---|
| ZBJArtF1c_incomplete | 116,572 | 3,608 | 3,288 / 1,911 / 1,567 |
| LepiLucF_incomplete | 37,471 | 980 | 2,374 / 1,813 / 1,454 |
| HymCOIF_incomplete | 33,345 | 768 | 2,185 / 1,977 / 1,234 |
| LCO1490_incomplete | 17,649 | 426 | 1,087 / 806 / 676 |
| **Total** | **205,037** | **5,782** | |

Top clusters in the thousands of reads confirm the hypothesis
concretely, not just plausibly -- that's not a pattern noise produces.
5,782 new polished consensus sequences recovered from data that was
previously 100% discarded.

**Disposition:** kept in a separate tier from the primary 8-bin
pipeline, same reasoning as the (now much smaller) genuine off-menu
bin -- no mock-community calibration exists for this category. Not
discarded either: every read that clusters well is fully represented in
the output, just labeled with what is and isn't independently
calibrated. Feeds into the conservative (8 bins only) vs. liberal
(8 bins + these) reporting split planned for the Phase-2.2 re-clustering
stage.

## Primer competition (LCO_HCO suppression)

The full-length Folmer product (`LCO1490`/`HCO2198`, ~730-750bp observed) is
severely underrepresented relative to its own forward-primer siblings:

| pair | reverse primer | raw reads |
|---|---|---:|
| LCO_HCO | HCO2198 (outer) | 6,040 |
| LCO_CFMRa | CO1CFMRa (nested) | 57,549 |
| LCO_mlCOIintR | mlCOIintR (nested) | 132,571 |

`CO1CFMRa` and `mlCOIintR` bind *inside* the Folmer amplicon (internal
priming). In one pooled reaction, that lets them intercept `LCO1490`-primed
extension before it reaches `HCO2198`; the resulting shorter product then
out-amplifies the full-length one every subsequent cycle, an effect that
compounds over 45 cycles. This is a known multiplex-PCR failure mode with
nested/overlapping primer sets, not specific to this dataset — worth stating
explicitly for the framework write-up, since it argues for either avoiding
nested primer pairs within one multiplex reaction, or explicitly budgeting
for and reporting this bias when the design requires them (as here, for
taxonomic-coverage reasons — see project rationale).

This explains `LCO_HCO`'s low *yield* (why so few full-length products
survive 45 cycles of competition against nested shorter ones) — it does
**not** explain the separate observation above, that the reads which *do*
survive land at a peak (~730-750bp) noticeably longer than the naive
primer-arithmetic estimate (~658bp, the standard Folmer-fragment figure).
Abundance and molecule length are different axes; a mechanism that
suppresses copy number has no obvious reason to also lengthen the surviving
molecules, and no such link was demonstrated here. An earlier draft of
this doc did imply competitive suppression explained the length gap too —
that was an unjustified leap, not a finding, and has been corrected here.

**Open question: why is the true `LCO_HCO` peak longer than naive
arithmetic predicts?** Not resolved. Attempted a direct diagnostic — parse
cutadapt's linked-adapter `--info-file` to recover each true `LCO_HCO`
read's insert length and how much sequence trails after the 3′ primer
match, to check for un-trimmed residual sequence — but the coordinate math
produced impossible results (negative insert lengths), indicating a
misunderstanding of how cutadapt reports the second half of a linked-adapter
match's position, not a real finding. No result from that attempt should be
treated as evidence either way. Left open rather than guessed at further;
revisit with a cleaner diagnostic (e.g. directly measuring reference span
from a `minimap2` alignment against the expected Folmer reference, the way
`cluster_polish_diagnostics.md`'s CIGAR-based coverage checks do, rather
than parsing cutadapt's own coordinate output).

## Generalizable takeaways (for the framework)

1. Always validate cutadapt demux output against real read-length
   distributions before trusting a length gate — literature amplicon sizes
   and post-trim observed sizes are in different reference frames whenever
   primers get stripped from the output.
2. Cross-check primer sequences against the literal source table, not a
   copy-of-a-copy; a single stray base silently cost real, correctly-sized
   reads.
3. In any multiplex reaction pooling more than a couple of primer pairs,
   budget for (a) off-menu combinations consuming a non-trivial fraction of
   reads, and (b) competitive suppression of longer/outer amplicons by
   nested shorter ones — both scale with cycle count.
4. Quantifying reads as {on-target primer pair, off-menu combination,
   unexplained} is a cheap, generalizable QC figure for any multiplex eDNA
   design, independent of downstream taxonomy.

## `LepiLuc` in barcode_71: not a real bin — a free false-positive calibration point

`LepiLucF`/`LepiLucR` was not part of `barcode_71`'s actual PCR reaction
(confirmed directly, not inferred from the data). Every read this pipeline
has ever attributed to the `LepiLuc` bin for this barcode is therefore a
false positive by construction -- there is no ambiguity to resolve the way
there normally would be for a low-yield bin. That makes it a ready-made
negative control for calibrating false-positive rates at each pipeline
stage, using data already in hand:

| stage | count | note |
|---|---:|---|
| raw reads (barcode_71 total) | 1,981,156 | — |
| demux: linked-adapter match | 732 | 0.037% of all raw reads spuriously match this pair's `-e 0.15` primer search -- a real per-primer-pair baseline false-positive rate for the demux step itself |
| survive length gate (272-352bp) | 97 | 86.8% of the 732 raw matches are rejected by the length gate alone -- a concrete, measured value for how much specificity the gate buys, not just the qualitative "yes we need it" argument from earlier in this doc |
| polished consensuses | 87 | minimal collapse via clustering (97->87) -- consistent with scattered, non-repeating noise rather than a real population of similar amplicons, which is what "not a real bin" predicts |
| survive chimera_filter | 81 | **6.9% flagged as chimeric despite there being no real chimeras possible in an entirely spurious population** -- not a real chimera rate, a direct empirical false-positive-rate calibration for vsearch's `--uchime_denovo` step on this data |

**Correction to `docs/cluster_polish_diagnostics.md`'s chimera-removal
section:** that doc's results table and the `HymCOI_LepR1` outlier
investigation both used `LepiLuc`'s 6.9% chimera rate as if it were a
normal bin's real rate (e.g. as a low-baseline comparison point alongside
`LCO_HCO`). That comparison is invalid -- `LepiLuc`'s number measures
chimera-detection false-positive rate on pure noise, not real chimera
formation. `LCO_HCO` remains a valid comparison point; `LepiLuc` should not
be read as "a real bin with a low rate" anywhere in this project's
documentation.

**Not yet checked: barcode-to-barcode crosstalk.** If `LepiLucF`/`LepiLucR`
*was* included in some other barcode's PCR within the same sequencing pool,
any genuine `LepiLuc` product in `barcode_71` (as opposed to pure
primer-matching noise) would represent index-hopping/barcode crosstalk
(the Dai et al. concern already flagged in the project's core design notes)
-- a second, distinct thing this natural negative control could measure,
separate from the primer-specificity numbers above. Not checkable with data
currently on this workstation -- only `barcode_71`'s raw reads are synced
locally (Phase 2 scope, one prototype barcode). Would need another
barcode's raw reads pulled from the LRZ archive, specifically one confirmed
to have received the `LepiLuc` primers, to test directly. Worth doing once
more barcodes are in scope (Phase 3 decontamination, or the full production
run) rather than a reason to pull extra data now.

## `demux_incomplete.py`'s core assumption breaks for conserved-motif primers

Follows directly from the `LepiLuc`-in-barcode_71 finding above: since
`LepiLucF` is confirmed absent from this barcode's PCR entirely (per the
user directly, not inferred), and `LepiLucF_incomplete` still recovered
15,939 consensuses with real, well-supported clusters (not scattered
noise), those reads' true origin needed explaining.

**Resolved via direct sequence inspection, not assumed.** Pulled the raw
(untrimmed) read behind `LepiLucF_incomplete`'s largest cluster (839
members) and re-ran the exact `demux_incomplete.py` cutadapt command on it
alone. Confirmed: the `LepiLucF` match is real per the script's own logic
(2 mismatches, within `-e 0.15`; position 17, legitimately inside the
documented 13-21bp window -- not a case of the window check failing).
Also found an exact `CO1CFMRa` match elsewhere in the same read, but
neither of `CO1CFMRa`'s real primer partners (`LCO1490`, `ZBJArtF1c`) was
present anywhere, ruling out "real `CO1CFMRa`-paired amplicon, just
mislabeled." Translated the full 301bp read in all 6 frames (invertebrate
mitochondrial code, correct for COI): one frame gives **zero stop codons**
across the entire read, with immediately-recognizable universally-conserved
COI motifs (e.g. `IGGFGNWLVPG`). This is unambiguously real, genuine COI
protein-coding sequence -- not noise, not a chimera, not crosstalk.

**The mechanism, once that's established, is straightforward:** `CO1CFMRa`
and `LepiLucF` are both short "universal" primers, deliberately designed
to bind *conserved* COI motifs so they work across diverse taxa. A
conserved motif shows up at a consistent relative position in *any*
sufficiently long real COI read, regardless of which primers actually
amplified that specific molecule. `demux_incomplete.py`'s whole validation
logic ("real primer matches cluster tightly at a consistent position;
chance matches scatter across the read" -- see the script's own docstring)
correctly rules out *random* noise, but has no way to distinguish a
genuinely conserved-motif coincidence from a true priming event, because
both produce the identical tight-clustering signature the check relies on.
True origin of any specific affected read (which reaction actually
produced it) is not recoverable from this alone.

**How widespread, checked across all 4 bins rather than assumed to
generalize from one bin:** for each `*_incomplete` bin, sampled 200 random
consensuses and checked for a match to any *other* primer (not the bin's
own labeled one):

| bin | chimera rate | conserved-motif confound rate |
|---|---:|---:|
| `ZBJArtF1c_incomplete` | 14.3% | 0.5% |
| `HymCOIF_incomplete` | 13.5% | 11.0% |
| `LCO1490_incomplete` | 5.7% (not elevated) | 2.5% |
| `LepiLucF_incomplete` | 18.1% | **18.5%** |

`LepiLucF_incomplete`'s confound rate tracks its chimera rate almost
exactly -- strong evidence the confound, not "incomplete-extension
molecules are real chimera precursors" (the mechanism proposed in
`docs/cluster_polish_diagnostics.md`'s chimera-removal section), is the
dominant driver of that bin's elevated rate. `LCO1490_incomplete` staying
low on both numbers together, consistently, isn't a coincidence.
`ZBJArtF1c_incomplete`'s low confound rate despite a still-elevated
chimera rate suggests its elevation has a genuinely different cause --
the original incomplete-extension-precursor mechanism most likely still
applies there. So: two real, distinct mechanisms are both present across
these four bins, in different proportions, not one clean story -- worth
keeping the confound and the chimera-formation explanations separate
going forward rather than picking one as *the* answer for all four.

**A further implication beyond mislabeling:** if a bin is a heterogeneous
mix of unrelated, mislabeled real fragments (not one coherent amplicon
population), `vsearch --uchime_denovo` has no way to know that -- its
model assumes candidates in the same input set are legitimate co-amplifying
templates, so it can call a spurious "chimera" between two genuinely
unrelated real sequences that simply happen to overlap. That reframes what
was checked earlier for `LepiLucF_incomplete`'s chimera calls (high
scores, sensible abundance pattern) -- those checks confirm the
*statistical signature* is real, not that the underlying biological
interpretation (true PCR chimera formation) is correct. A mislabeled input
set is a failure mode the chimera detector's own internal checks cannot
see.

## Cross-bin duplicate detection (`cross_bin_dedup`): built, validated, real result

Implemented as a mitigation for the actual identified harm above -- not
mislabeling itself, but the risk that a real detection captured (correctly
or not) in a `*_incomplete` bin is also independently captured in its true
bin, silently counting the same detection twice in the liberal reporting
tier. Deliberately does not try to fix or relabel the recovery method
itself (`demux_incomplete.py` is unchanged) -- a nested-primer-aware patch
to that script was considered and set aside as too easy to get subtly
wrong (see the discussion in this doc's git history); checking for
duplicates directly, after the fact, catches the actual harm regardless of
which mechanism caused the mislabeling, including ones not yet found.

**Design** (`workflow/scripts/cross_bin_dedup.py`, `workflow/rules/
dedup.smk`): aligns every `*_incomplete`-bin OTU against a pooled index of
the 8 primary bins' OTUs (minimap2), plus pairwise comparisons between the
4 `*_incomplete` bins themselves. A pair counts as the same detection only
if identity >= 0.99 (matching the project's existing species-level
threshold, not a new number) AND alignment coverage >= 80% of *both*
sequences -- deliberately mirroring the `-aL` lesson from the clustering
fix earlier in this project: checking coverage against only one side is
exactly what let a short, coincidental overlap look like a strong match
before. Flags only, via a report TSV -- doesn't relabel or delete
anything; downstream counting/taxonomy work (Phase 3, not yet built) can
consult it.

**A real memory bug caught before it did more damage.** First
implementation reused `polish_clusters.py`'s `-k8 -w1` minimap2 seeding
tuning without reconsidering it for this different context. That setting
is safe in `polish_clusters.py` because each call there has exactly one
tiny target sequence (a single cluster's draft); here the reference is a
pooled index of ~145,000 sequences, and `-w1` (near-zero minimizer
downsampling) blew the index up to 4.2GB RSS and climbing, on a system
already down to 804MB free -- confirmed directly (`ps`/`free`) before it
caused a second crash. Also unnecessary on its own merits: this is a
>=99%-identity near-exact-match search, not rescuing weak signal from
noisy raw reads, so it never needed aggressive seeding sensitivity.
Switched to stock `map-ont` defaults (k=15, w=10): peak memory dropped to
504MB and the same test query finished in 3.2s instead of hanging.

**Result on barcode_71** (all 12 bins, ~145K primary + ~74K
`*_incomplete` OTUs): 505 duplicate pairs flagged (0.68% of `*_incomplete`
OTUs) --

| query bin | flagged |
|---|---:|
| `ZBJArtF1c_incomplete` | 260 |
| `HymCOIF_incomplete` | 136 |
| `LCO1490_incomplete` | 75 |
| `LepiLucF_incomplete` | 34 |

Roughly half the flagged pairs are against the 8 primary bins (the
mechanism investigated above); roughly half are `*_incomplete`-vs-
`*_incomplete` -- the same real molecule independently swept into two
different mislabeled bins, confirming that comparison was worth including.

**Worth noting, not a contradiction:** `ZBJArtF1c_incomplete` has the
*most* flagged duplicates despite the *lowest* conserved-motif confound
rate measured earlier (0.5%, see above). This check catches more than
just that one mechanism -- a genuinely correctly-labeled incomplete-
extension fragment can still be a near-complete duplicate of something
already captured in its own true primary bin, with no primer-motif
confound involved at all, just two pieces of evidence for the same real
molecule. That's exactly the double-counting risk this was built to catch
regardless of root cause.

## Trivial partial-match bug in linked-adapter demux: found, fixed, and it reveals `LCO_HCO` has essentially no real signal

**The bug.** cutadapt's `-O`/`--overlap` (minimum bases required for a partial
adapter match) defaulted to 3 -- its own tool default, never overridden.
For a linked adapter's trailing half, this meant cutadapt could "trim" a
read based on as little as 3 coincidentally-matching bases, treating that
as if it were a real primer boundary. Confirmed directly on real
`LCO_HCO` reads: 9 of 10 sampled raw reads had **no complete `HCO2198`
match anywhere in the read at all** (checked exhaustively, generous
tolerance, full read length), yet cutadapt matched and trimmed every one
of them anyway, using exactly the same 3-base fragment each time ("TAA" --
literally just the first 3 bases of `HCO2198`'s reverse complement). This
is what was producing the ~730-750bp `LCO_HCO` peak flagged as unexplained
in this doc's length-gate section above -- not real insert length, an
artifact of a coincidental 3-mer (expected roughly every ~64bp by chance)
determining where the read got cut.

**Fix: `demux.overlap: 15`** (`config.yaml`, wired into `rule
demux_by_primer`). Also surfaced `demux.error_rate` as an explicit config
value while touching this -- it was previously a hidden Python-level
default (`0.15`) never visible in `config.yaml`, inconsistent with this
project's "nothing hardcoded in rules" convention.

**Validated against a ground truth this project already has: the
`LepiLuc` negative control** (confirmed absent from this barcode
entirely -- see above). Default `-O` let 732 spurious `LepiLuc` matches
through; `-O 15` cut that to 15 -- a 98% reduction in matches we know
with certainty are all false positives. That's real evidence `-O 15`
discriminates genuine matches from coincidental ones, not just an
indiscriminate yield cut.

**Effect on the other 7 bins: real yield cost, but clean.** Every bin
loses some yield at `-O 15` (5-43% of matches), which was not initially
obvious or assumed away -- checked directly per bin. For `ZBJ_CFMRa` and
`Ins_16S` (checked in detail), the surviving matches are essentially
full-length (`ZBJ_CFMRa`: median 23/23bp; `Ins_16S`: median 20/20bp) --
consistent with genuinely truncated/incomplete reads being correctly
excluded, not a sign of lost real signal. `Ins_16S` in particular
(different gene, no other same-gene "universal" primer in this panel to
cross-match against) is the cleanest case.

### `LCO_HCO`: the full-length Folmer product is not reliably present in this dataset

Fixing the trivial-match bug doesn't rescue `LCO_HCO` -- it reveals why
there was never much to rescue. Checked precisely, not estimated:

| stage | count | % of 1,981,156 total reads |
|---|---:|---:|
| raw linked-adapter match (`-O` default) | 6,040 | 0.305% |
| survive `-O 15` (real overlap, not the 3bp artifact) | 139 | 0.007% |
| survive a check for *any other primer's motif* (all 139 checked) | **4** | **0.0002%** |

135 of 139 `-O 15` survivors (97.1%) carry another primer's motif
somewhere in the read -- the same universal/conserved-COI-motif confound
already characterized for `LepiLucF`/`CO1CFMRa`/`HymCOIF` above, now
confirmed to affect `HCO2198` too (it is exactly the same category of
primer: short, degenerate, designed to bind a conserved region so it
works broadly). Confound breakdown across those 135: `LepR1` (120),
`CO1CFMRa` (85), `ZBJArtF1c` (81), `mlCOIintR` (80), `HymCOIF` (50),
`LepiLucF` (16), `LepiLucR` (3) -- essentially every other COI-region
primer in the panel, consistent with these being generic, real COI
fragments of unclear origin rather than anything specific to one confound
mechanism.

**The remaining 4 "clean" reads are not strong evidence of real signal
either.** 0.0002% is below `LepiLuc`'s own confirmed-false-positive noise
floor (0.037%, and `LepiLuc` is a primer *guaranteed* absent from this
barcode). If a primer we know for certain isn't here still produces 185x
more raw noise than `LCO_HCO`'s entire "clean" survivor count, 4 reads
cannot be read as confident evidence of genuine full-length Folmer
product in this sample.

**Worth stating plainly, not hedging:** the ~700bp full Folmer product is
not reliably captured in this eDNA dataset. This is consistent with basic
eDNA biology, not just a pipeline limitation -- environmental DNA
degrades progressively after shedding, and longer intact fragments survive
and amplify less well than shorter ones. Designing an amplicon around the
full ~700bp region for eDNA (as opposed to fresh tissue) works against
that degradation pattern from the start. `LCO_HCO` should be treated as
unreliable for this barcode -- likely for this whole dataset, since the
mechanism (fragment length vs. eDNA degradation) isn't barcode-specific --
similar in spirit to how the off-menu bin and `*_incomplete` tier are
already kept out of the primary, trusted results rather than forced to
look more reliable than they are.

**Confirmed end-to-end, not just via standalone tests.** Re-ran the full
barcode_71 pipeline (demux through recluster + cross-bin dedup, all 12
bins, `-O 15` applied) rather than trusting the isolated `-O`-comparison
tests alone. Result: `LCO_HCO` drops to **3 total gated reads** for the
entire barcode (down from 496 consensuses / 443 OTUs under the old,
buggy demux) -- 3 singletons, no clustering, nothing left to investigate
further. The other 7 bins produced sensible OTU counts in the same
general range as before, and cross-bin dedup found a similar number of
duplicate pairs (580 vs. the earlier 505) -- no sign the `-O 15` change
broke anything elsewhere. Full run: 71/71 jobs, no errors, 5h1m.

**Project-wide status: expectation, not yet a confirmed fact.** The `-O 15`
fix is global config, so it applies identically to every barcode in the
full 90-barcode run without any barcode-specific carve-out. The causal
mechanisms behind `LCO_HCO`'s collapse here -- `HCO2198` being a
conserved, broadly cross-matching motif, and eDNA degradation
disfavoring the longest (~700bp) intact product -- are structural, not
particular to barcode_71's PCR or sequencing run, so the same collapse
is expected in the other 89 barcodes too. But that's an expectation to
verify against real multi-barcode data as the full run comes in, not a
settled conclusion yet -- don't hard-code an exclusion for `LCO_HCO`
anywhere in the pipeline on the strength of one barcode.
