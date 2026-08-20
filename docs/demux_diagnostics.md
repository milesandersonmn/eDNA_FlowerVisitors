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
   naive primer-subtraction estimate, for reasons covered below.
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

## Off-menu primer combinations

With 11 primers pooled in one multiplex reaction (the "Freising Primer Set"),
combinations never intended by the design are chemically free to form. We
tested all 13 untested forward x reverse COI combinations against the
`unknown` bin; four account for the bulk of it:

| combination | reads |
|---|---:|
| LepiLucF x CO1CFMRa | 44,339 |
| HymCOIF x CO1CFMRa | 37,318 |
| HymCOIF x mlCOIintR | 16,098 |
| LepiLucF x mlCOIintR | 13,367 |
| (9 smaller combinations) | 20,981 |
| **Total off-menu** | **132,185** |

`CO1CFMRa` and `mlCOIintR` — already the reverse-primer partner in 4 of the 8
intended pairs — account for 81.7% of off-menu matches too, consistent with
them being unusually efficient/promiscuous binders (same property that,
combined with a 45-cycle protocol, is believed to competitively suppress the
full-length `LCO_HCO` product; see "Primer competition" below).

**Disposition:** off-menu reads are tracked separately
(`results/demux_offmenu/`, once wired into Snakemake) and excluded from the
primary `taxa_detected.tsv`. Reasoning: no literature-validated amplicon
length window exists for these pairings (Table 2 in the source manuscript
only validates the 8 intended combinations by Geneious alignment), and more
importantly, the Phase-4 mock-community calibration — the basis for this
pipeline's confidence in false-positive/chimera rates — was designed around
the 8 intended pairs only. Folding uncalibrated bins into the primary result
table would understate its actual confidence level. They remain available as
a labeled secondary dataset rather than being discarded outright.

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
