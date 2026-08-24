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
gate. `LCO_HCO` and `LepiLuc` remain low-yield (10-14% survival) for reasons
believed genuine rather than a pipeline defect (see below), not yet
independently confirmed.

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
