# Phase 3 (taxonomy) diagnostics

## BLAST sseqid-wrapping bug: found, fixed, verified on real data

`rule blast` runs against a reference DB built with `makeblastdb -parse_seqids`
(`resources/build_reference_db.sh`). That flag makes BLAST recognize
INSD-format accessions (GenBank/EMBL/DDBJ) and re-tag them in its OWN output
as `gb|ACCESSION.VERSION|` / `emb|...|` / `dbj|...|` -- confirmed directly on
real `blastn -outfmt 6` output against barcode_71/ZBJ_CFMRa: every `sseqid`
came back wrapped this way, consistently across all three source-db prefixes
actually present in the reference DB.

`lca.py`'s `resolve_taxids` queries NCBI esummary using these wrapped
strings as the `id` parameter -- and NCBI **tolerates** that (silently
parses out the real accession server-side and returns a normal result).
But the response's own `accessionversion` field reports back the CLEAN
accession (`AB002173.1`, no wrapper), and the original code cached results
keyed by that clean value, not by the wrapped string that was actually
queried. Every later lookup (`accession in acc_cache`) used the wrapped
`sseqid` again and never matched its own cached entry -- **0/76,071
accessions matched on the real run**, `all_taxids` came out empty, nothing
was ever passed to `resolve_lineages`, and the job still exited 0 ("success")
with 32,855 OTUs "assigned" -- 31,979 of them (97.3%) `unassigned` and the
rest missing their genus/species names outright. No error, no warning,
looked like a completed run.

**Not caught by output volume or exit code -- caught by actually reading
the output distribution** (rank counts, sampled a "genus" row with a blank
name, traced it back through the caches by hand). This is exactly the kind
of silent-degradation failure mode the `-aL`/dedup/chimera-header bugs
already found this project were each different instances of -- validate
that intermediate data survived each step, don't just check that the step
exited cleanly.

**Fix:** `clean_sseqid()` strips the `xxx|...|` wrapper before the string is
ever used as a cache key or query parameter -- on both the query side and
the lookup side, so they agree regardless of what NCBI's response reports
back. Applied where `sseqid` first enters `hits_by_query` in `main()`, so
every downstream use (querying, caching, looking up) is already normalized.

**Also fixed alongside this:** `resolve_taxids`/`resolve_lineages` batched
POST calls now WARN (not silently continue) if a batch returns fewer
records than requested -- this class of bug (valid response, wrong/partial
content, no exception) is exactly what let the sseqid mismatch hide across
three consecutive re-runs before it was caught by hand. Also switched these
two calls from GET to POST -- confirmed necessary separately: a 200-accession
batch in a GET query string hit NCBI's own URL-length limit (HTTP 414),
which POST doesn't have.

## Real, verified result: barcode_71 / `ZBJ_CFMRa`

Full pipeline run for real (`blast` -> `lca_assign`) after the fix, 46,125
OTUs in, 32,855 with at least one qualifying BLAST hit (coverage >=
`taxonomy.min_query_coverage`):

| rank | n OTUs |
|---|---|
| species | 23,380 |
| family | 6,757 |
| order | 1,492 |
| genus | 1,031 |
| class | 195 |

Top species calls are real, plausible flower-visitor/arthropod taxa, not
noise: `Eupithecia distinctaria` (a moth), `Haplothrips leucanthemi` and
`Thrips sp.` (thrips), `Calocoris affinis` (a plant bug), `Anastrangalia
sanguinolenta` (a longhorn beetle), alongside a large `Cecidomyiidae`
(gall midge) presence -- both named species and BOLD-style provisional BINs
(`Cecidomyiidae sp. BIOUG32051-C01` etc.), consistent with that family being
real but taxonomically under-described. Spot-checked one blank-`genus`
row (`cluster_592`, best hit `Cecidomyiidae sp. BIOUG32051-C01`,
identity 97.5%): NCBI's own taxonomy record for that taxon genuinely has no
genus rank in its lineage (jumps family -> species-level placeholder) --
a real taxonomic gap for this group, not a code bug. `rank_ceiling` (species
vs. genus vs. unrestricted by identity) and the LCA-margin agreement check
are both working as designed -- e.g. `cluster_592` capped at genus despite
its best hit nominally being species-level, because 97.5% identity is below
`taxonomy.species_identity` (0.99).

This is the first real signal this reanalysis has produced that looks
like actual flower-visitor community data, not a pipeline artifact --
worth keeping in mind as a sanity anchor for the rest of Phase 3.

## GBIF name gaps were being reported as range demotions (fixed)

`gbif_check.py` treated "GBIF's backbone doesn't contain this species
name" the same as "this species has no records in the sample's country."
GBIF's `species/match` answers an unknown binomial with its genus
(`matchType: HIGHERRANK`), and the coarser-rank path then reported
`demoted_to_genus`. Real case: barcode_71 *Teucriogethes obscurus*
(11 OTUs, 475 reads, 100% identity, 10.7% gap to the nearest congener)
was demoted although GBIF simply doesn't know the name. Fixed: a plain
binomial whose GBIF match is only its own genus now keeps its species
call with status `species_not_in_gbif` (genus range still checked; if the
genus has no in-country records, the normal demotion path applies).
Placeholders (`Cecidomyiidae sp. BOLD-...`) are not binomials and still
demote, which is correct for them. In barcode_71 this affected only
*Teucriogethes*; there are no genuine range demotions of named species
there.

## Congener-gap check on species calls (`congener_check.py`)

New rule between `gbif_plausibility` and `confidence_tier`. For each
species-rank OTU: identity to the called species minus identity to the
nearest other species of the same genus among the BLAST hits, plus
whether that congener has GBIF records in the sample's country. Flag
only (`species_check` column); rank/taxon are never changed.

Why: in the mock community both wrong species calls (*Tabanus
sapporoenus*, *Catocala aholibah*) had a congener only ~0.6-0.7% behind,
but so did correct ones (*C. sponsa* 0.6-1.0%, *Bombus ruderarius* 1.25%
vs *B. humilis*). A small gap therefore means ambiguous, not wrong;
geography is the extra discriminator. `confidence.min_congener_gap`
(3%) is the conventional COI barcode gap, not fitted.

barcode_71, the 28 named non-thrips species calls with >=5 polished reads
over all 19 bins (re-counted 2026-12-02 after the fixes below; the
2026-11-16 count was 17/5/6, with *Tephritis neesii*, *Terellia
longicauda* and *Sideridis rivularis* then robust). Per taxon, OTUs
without a usable congener test are uninformative; of the rest, one
ambiguous OTU makes the taxon ambiguous:
- robust, clear gap (>=3%) or every close congener absent from Germany
  (14): *Eupithecia distinctaria, Calocoris affinis, Cephalops
  obtusinervis, Teucriogethes obscurus, Anaspis rufilabris, Larinus
  obtusus, Orius niger, Phytocoris populi, Cnephasia pasiuana,
  Eusphalerum pallens, Hylaeus difformis, Hypera viciae, Nemophora
  cupriacella, Empis prodromus*
- ambiguous, a close congener recorded in Germany or unnamed (7):
  *Stenotus binotatus* (unnamed *Stenotus* BIN, 0.5%), *Ozirhincus
  anthemidis* (*O. millefolii*), *Tephritis neesii* (8 congeners within
  3%, incl. *T. angustipennis* and *T. cometa*), *Stictopleurus
  punctatonervosus* (*S. minutus*, absent from DE, tied with an unnamed
  *Stictopleurus* sp.), *Terellia longicauda* (*T. serratulae* tied with
  the absent *T. nigripalpis*), *Crambus lathoniellus* (*C. ericella*, *C.
  pascuella*), *Olibrus millefolii* (*O. aeneus*)
- untestable, no congener among the hits (6): *Anastrangalia
  sanguinolenta, Malvapion malvae, Fabogethes nigrescens, Acanthiophilus
  helianthi, Pontoturania posterana, Rhagonycha fulva*; hit list cut off
  inside the gap (1): *Sideridis rivularis* (*S. honeyi*, absent, 1.7%)

After the naming fix of 2026-12-07 (GBIF accepted names, see the section
on synonyms below): 29 calls, 15 robust / 7 ambiguous / 7 untestable;
with the deeper hit lists of 2026-12-08 (section "Untestable species
calls" below): 19 / 9 / 1; with the majority-of-reads rule of
2026-12-09, which replaces "one ambiguous OTU makes the taxon ambiguous"
(section "Robustness class in the final table"): 20 / 8 / 1.
New: *Meligethes planiusculus* (31 reads, robust; nearest congener
*Afrogethes canariensis*, absent from Germany, 1.9%). Renamed to GBIF's
accepted names: *Crambus lathoniellus* is now *C. nemorella*,
*Fabogethes nigrescens* is now *Meligethes nigrescens*.

Per-OTU results can mix within one taxon (*E. distinctaria*: 6 OTUs
clear_gap, 103 no_congener_in_hits), hence the rule above. Weighting
the robust/ambiguous OTUs by reads instead changes 3 taxa in the four
field barcodes (barcode_53 *Pinalitus cervinus*, 333 robust vs 7
ambiguous reads; barcode_79 *Orius niger* and *Atylotus rusticus*). On
2026-11-16 only 7 of 167 no-congener OTUs had every hit equal to the
called species (`hits_saturated_by_species`); the rest had no congener in
the hit list -- though some of those lists are cut off inside the gap
(see below), so "no congener" does not always mean the database lacks
one.

**Fixed 2026-12-02: every congener within the gap is checked.** The first
version looked only at the nearest congener, with ties going to whichever
reference BLAST listed first, so a second congener within 3% was never
seen. In barcodes 71/53/79/86, 665 of 675 OTUs labelled
`close_congener_absent_from_country` had another congener within 3% that
was unnamed (650, almost all barcode_79 *Stictopleurus punctatonervosus*:
*S. minutus*, absent from Germany, ties an unnamed *Stictopleurus* sp. at
98.8%) or recorded in Germany (15: *Lygus gemellatus*, tied with *L.
pratensis* and *L. wagneri*; *Tephritis neesii*; *Terellia longicauda*);
3 `close_unnamed_congener` OTUs also had one in Germany. Now the most
cautious state among all congeners within the gap sets the label, and a
`close_congeners` column lists them with their states.

"Absent" also requires the hit list to reach past the gap. The
*Stictopleurus* list is the full 50 hits (41 *S. punctatonervosus*, 5 *S.
minutus*, 4 unnamed), all >= 98.77%, while the database holds the German
*S. abutilon* (16 sequences), *S. crassicornis* (18) and *S. pictus* (4);
none appears in the hits of any of the 702 *S. punctatonervosus* OTUs.
When BLAST returned `max_hits_per_query` subjects and the last is within
the gap, a would-be `close_congener_absent_from_country` is now
`hits_truncated_within_gap` (untestable): 6 of the remaining 10 OTUs
(*Semiaphis dauci*, *Sideridis rivularis*). A list counts as cut off
inside the gap when it holds `max_hits_per_query` distinct subjects and
the weakest one's best identity is within the gap of the called
species. Truncation is common -- 1,957 of 2,103
`hits_saturated_by_species` and 114 of 326 `no_congener_in_hits` OTUs --
but those labels are untestable already.

Flags only: no call, confidence tier or taxon summary changed, and the
mock community (no country) kept every label.

### Open: GBIF "> 0 records" is too lax a range test

Re-running the mock community as if it were a German sample (GBIF first,
then congener_check) showed *Catocala aholibah*, a North American moth,
passing as `range_plausible` on a single German GBIF record. A minimum
country count can't fix this without losing real taxa: barcode_71's
*Cephalops obtusinervis* (1,073 reads, 9.3% gap) also has exactly 1
German record. The share of a species' global records falling in the
sample's continent separates them cleanly on the cases checked:

| species | DE | Europe | global | Europe share |
|---|---|---|---|---|
| *Catocala aholibah* (wrong, mock) | 1 | 1 | 1,742 | 0.1% |
| *Tabanus sapporoenus* (wrong, mock) | 0 | 0 | 59 | 0% |
| *Aromia bungii* (invasive) | 5 | 32 | 1,523 | 2.1% |
| *Ozirhincus anthemidis* | 3 | 7 | 69 | 10% |
| *Fabogethes nigrescens* | 13 | 60 | 219 | 27% |
| *Cephalops obtusinervis* | 1 | 88 | 92 | 96% |
| *Empis prodromus* | 3 | 366 | 369 | 99% |

Implemented as a flag, not a demotion: `gbif_status = range_marginal`
when the Europe (or, for Madagascar, Africa) share is below
`gbif.min_continent_share` (0.01); `confidence_tier` adds
`range_marginal` to `confidence_reason`. Checked against every genus- and
species-level name in the mock community (run as if German) and
barcode_71, 91 names: the only one below 10% is *Catocala aholibah*
(0.06%); the next lowest is *Ozirhincus anthemidis* (10.1%), then several
gall-midge genera (10-11%). No barcode_71 call is flagged. The threshold
is still provisional; the obvious untested risk is a cosmopolitan species
in an under-recorded region (Madagascar samples).

## Family identity floor and partial-coverage hits (`lca.py`)

Two gaps in the rank ceiling, both found on the mock community and
barcode_71 (2026-11-30).

**No floor below family.** Any best hit under `genus_identity` became a
family call, however weak: barcode_71 had 106 Epipyropidae OTUs
(planthopper-parasite moths, essentially absent from Germany) at a median
78.5% identity. Mock-community family calls by best-hit identity:

| identity | correct | wrong | precision |
|---|---:|---:|---:|
| 76-80% | 0 | 6 | 0.00 |
| 80-84% | 16 | 10 | 0.62 |
| 84-86% | 32 | 7 | 0.82 |
| 86-88% | 75 | 10 | 0.88 |
| 88-90% | 131 | 13 | 0.91 |
| 90%+ | 1,371 | 46 | 0.97 |

(Conopidae/*Zodion* excluded: possibly real DNA in the pool.) Added
`taxonomy.family_identity: 0.85`; below it the call is capped at order.
On barcode_71 this moves 37% of family-rank OTUs (102k reads) to order,
mostly thrips and gall midges, which already sat at 85-90% because of
reference gaps. Provisional: the mock is HAC-basecalled, the field data
fast, so field identities run lower for the same taxa.

**Partial-coverage hits were ignored outright.** Hits below
`min_query_coverage` (0.80) were dropped before the LCA, so when the true
best match covered only part of a read, the call fell back to a weaker
full-coverage hit. Mock example: 17 reads of *Bombylius* matched
*Bombylius* at 92% over 70-79% coverage; with those dropped, 87.5% hits
named the OTUs Psychodidae. Now hits with coverage in
[`min_partial_coverage` (0.50), `min_query_coverage`) cannot anchor a
call but join the LCA set when they are clearly closer -- by more than
`lca_margin` -- than the best full-coverage hit, so a contradicting partial
hit coarsens the call.

A first version let partial hits join when merely *as close* as the best
full-coverage hit. That was wrong: on barcode_71 a 72%-coverage
*Calocoris alpestris* reference, identical over its short span, demoted
5,572 reads of 100%-identity *C. affinis* to genus. A partial hit that is
only as close says nothing about the uncovered part of the read, where
species can differ; only a clearly closer partial hit shows the
full-coverage set missed the real closest relative.

Effect (final rule, reads weighted by support):

- Mock, all 190 bins: wrong-name reads 179 -> 132; correct reads 8,069 ->
  8,071; the 17 Psychodidae reads now read Diptera (correct, coarser).
- barcode_71 primer-pair bins: 87.6k reads family -> order and 17.1k
  family -> class (floor plus partial hits); 33 reads of *C. affinis*
  species -> genus. No other named species changes.

## Per-sample taxon summary (`taxon_summary.py`)

`confidence_tier` judges each OTU alone, so a taxon split over many small
clusters (several primer bins, plus 1-2 read clusters too small to polish)
is flagged low everywhere even when the sample holds plenty of its reads.
`rule taxon_summary` pools each (rank, taxon) across all bins of one
barcode and re-applies `confidence.min_reads_high` to the pooled total.

Pooling unrestricted would lift too much on fast-basecalled field data:
on barcode_71, ~50 families made entirely of unpolished single reads
(several implausible for Germany, e.g. Epipyropidae at 78.5% before the
family floor). So a taxon with no high-confidence OTU is lifted only if
its pooled reads reach the floor AND at least one of its OTUs is
polished; any range_implausible/range_marginal OTU keeps it low.

Mock community, per replicate (rank species/genus/family/order):
pooling lifts 36 correct names and 5 wrong ones -- all 5 the
*Zodion*/Conopidae and *Eupeodes* signals, which may be real DNA in the
pool. barcode_71 (primer-pair bins plus whatever single-primer bins exist
at run time): 16 taxa lifted, all plausible (e.g. Tephritidae,
Curculionidae, *Olibrus*, *Phytocoris*, *Campiglossa*). The polished
guard is weak at the margin -- a taxon can qualify on 3 polished reads
(Saturniidae: 79 reads, 3 polished) -- and is provisional like the floor.

## Calls with a rank but no name (`lca.py`, fixed 2026-12-02)

When the identity ceiling capped a call at a rank the reference lineage
does not name, `lca.py` reported that rank with a blank taxon. Cause:
placeholder species such as *Cecidomyiidae sp. BIOUG32051-C01* carry a
species and a family but no genus -- 50,270 of the 133,755 cached
lineages (38%). A 97.5% best hit to one is capped at genus, and the genus
name was read straight off the first lineage: none, written as "".
`taxon_summary` skips blank names, so these reads dropped out of the
per-sample summary. Species-level calls were never affected.

Fix: name the call at the deepest rank at or above the capped rank that
every within-margin lineage shares (`shared_name_at_or_above`). An OTU
with no LCA at all is now unassigned instead of getting the ceiling rank
with a blank or first-hit name (no such case in the current data).

Effect on all finished tables (primer-pair bins plus the single-primer
bins finished so far), checked by re-running `lca.py` on barcode_71
`ZBJ_CFMRa` (465 blank rows renamed, the other 32,390 identical) and by
re-applying the rule to every BLAST table: only blank calls change, no
named call changes.

| sample | OTUs | reads | now named |
|---|---:|---:|---|
| barcode_71 | 1,340 | 127,894 (11%) | Cecidomyiidae 126,254; Thysanoptera 1,127; Diptera 397 |
| barcode_79 | 133 | 2,315 | Cecidomyiidae 2,170 |
| barcode_86 | 254 | 379 | mostly Thysanoptera (289) |
| barcode_53 | 27 | 49 | Cecidomyiidae 16 |
| mock | 43 | 49 | Insecta 44 |

In barcode_71 these are mostly gall midges: 126k reads, almost all in
high-confidence OTUs, missing from the taxon summary on top of the 423k
reads already called Cecidomyiidae (+30%, 549k in all). With every
single-primer bin finished: 588,913 barcode_71 reads at family
Cecidomyiidae (46% of classified reads), plus 106,232 (8.3%) on
*Cecidomyiidae* sp. BIOUG32051-C01.

## BLAST hit limit (`taxonomy.max_hits_per_query`): kept at 50

Checked 2026-12-02 whether fewer hits per OTU would shorten BLAST.

Time, 300 random OTUs per bin, one thread, same database and options:

| hits kept | barcode_71 `mlCOIintR_incomplete` | barcode_53 `ZBJArtF1c_incomplete` |
|---|---:|---:|
| 50 | 239 s | 127 s |
| 15 | 259 s | 95 s |
| 5 | 233 s | 101 s |

No saving beyond run-to-run noise on the slow bin, ~25% on the fast one:
most of the time is finding and scoring every matching reference, which
the limit does not reduce.

Accuracy, by re-applying `lca.py`'s rule to the first N subjects of each
finished table (matches real `-max_target_seqs 15`/`5` runs for 562 of
567 test OTUs): a shorter list hides equally close references, so calls
become more specific by BLAST's ordering of ties rather than by evidence.
At 15 hits, barcode_71 calls change for ~23k reads (2%), e.g. 1,225 reads
from Miridae to *Stenotus binotatus*, and 5,364 reads lose their call; in
the mock 610 reads get more specific, mostly by luck correctly (318
*Macroglossum* reads to *M. stellatarum*) but including 53 reads of
*Eupeodes aberrantis*, picked from a 100% tie with *E. lapponicus*. At 5
hits, 377 mock reads land on names not in the mock. 50 is also enough:
OTUs whose 50th hit still ties the best are almost all already at order or
family (456 barcode_71 reads at genus or species).

## BLAST threading (`-mt_mode`): splitting by database is ~2x faster

blastn 2.15.0 chooses how to use its threads (`-mt_mode 0`, automatic):
for megablast against a database under 6 Gbases (ours: 1.83 Gbases, 3.03M
sequences) it splits the work by query once the query file exceeds
10 MB, and by database below that (`s_GetMT1Cutoffs` in the BLAST+
source). Split by query, only ~3.6 of 8 threads were busy on average.

Test (2026-12-02): 4,000 random OTUs of barcode_71
`mlCOIintR_incomplete` with `-mt_mode 2` (split by database), 8 threads:
654 s, 6.1 OTUs/s, ~7.4 CPUs busy. Production's automatic run of the
whole bin (37,757 OTUs, 14.8 MB, so split by query): 12,551 s, 3.0
OTUs/s. The test shared the machine with production BLAST, so ~2x is
conservative. All 4,000 OTUs got the same call; 3,992 hit lists were
byte-identical and 8 swapped 1-4 of their 50 subjects at the tail
(78-88% identity, calls at order/family).

Scale: 15 of the 76 bins of barcodes 71/53/79/86 have query files over
10 MB (primer-pair and single-primer). In the single-primer rebuild,
36.8 of 40.8 h of BLAST went to such files.

In `rule blast` from 2026-12-07 (`taxonomy.blast_mt_mode: 2`). The
existing BLAST tables were kept, not rerun: every mock query file (all
under 90 kB) and 61 of the 76 field files are under 10 MB, so the
automatic mode had already split them by database. By the test above,
rerunning the 15 large ones would reorder the tail of ~0.2% of hit lists
without changing a call.

## Field barcodes 71, 53, 79, 86 (2026-12-02)

All four come from one sequencing run: every read carries run ID
`9da85260-6171-44d9-9bf9-dd393627d51e` (flow cell PBG34089, started
2025-09-10), checked over all 1.98-3.00M reads per barcode.

Composition (`taxon_summary`, share of each barcode's classified reads,
all ranks pooled by family; numbers after the 2026-12-07 naming fix):
barcode_71 Cecidomyiidae 54.5%, thrips 25.6% (order total), Geometridae
10.5%; barcode_53 Nitidulidae 87.5% (*Meligethes planiusculus* 20.1% at
species and *Meligethes* 46.0% at genus; most of the rest is below 97%
identity, at family), Thripidae 8.3%; barcode_79 Rhopalidae 64.1%,
Thripidae 26.2%, Miridae 6.5%; barcode_86 thrips 50.9%, Syrphidae 30.3%,
Cantharidae 12.0%. The dominant taxa differ completely between the four
samples.

Largest species-level calls: barcode_71 *Cecidomyiidae* sp.
BIOUG32051-C01 8.3%, *Eupithecia distinctaria* 2.6%; barcode_53 *M.
planiusculus* 20.1%, *Thrips tabaci* 4.0%; barcode_79 *Stictopleurus
punctatonervosus* 23.2%, *T. tabaci* 11.0%; barcode_86 *T. tabaci* 18.6%,
*Eristalis tenax* 9.4% (plus *Eristalis* 13.4% at genus), *Aeolothrips
intermedius* 2.3%, *Rhagonycha fulva* 1.6%.

Species-call robustness (named non-thrips species calls with >=5 polished
reads), now the `robustness` column of `taxon_summary` and the final
table: with the deeper hit lists and GBIF fallback of 2026-12-08 and the
majority-of-reads rule of 2026-12-09 (sections "Untestable species calls"
and "Robustness class in the final table" below). With the deeper lists
under the earlier rule (one ambiguous OTU makes the call ambiguous)
29/19/9/1, 25/14/10/1, 31/15/15/1, 29/17/10/2; before the deeper lists
29/15/7/7, 25/7/8/10, 31/9/13/9, 29/11/9/9; before the naming fix
28/14/7/7, 25/7/8/10, 30/8/13/9, 28/10/9/9:

| barcode | calls | robust | ambiguous | untestable |
|---|---:|---:|---:|---:|
| 71 | 29 | 20 | 8 | 1 |
| 53 | 25 | 15 | 9 | 1 |
| 79 | 31 | 17 | 13 | 1 |
| 86 | 29 | 17 | 10 | 2 |

Two of the largest signals are ambiguous: *S. punctatonervosus* (unnamed
*Stictopleurus* sp. tied with *S. minutus*, and the three German
congeners in the database cut off by the 50-hit limit, see above) and
*E. tenax* (*E. obscura*, GBIF's accepted name for *E. pseudorupium*,
recorded in Germany, 2.3-3.0% behind in 18 of 515 polished OTUs).

**The same species recur in every barcode.** 17 species calls appear in
all four barcodes (>=5 polished reads each): 17 of the 25-31 calls per
barcode. Eight are much larger in one barcode than in the other three
(*S. punctatonervosus* 539,971 reads in 79 vs 20-44; *M. planiusculus*
340,175 in 53 vs 22-44; *E. distinctaria* 33,171 in 71 vs 5-8; *R.
fulva* 30,144 in 86 vs 5-7; *Acanthiophilus helianthi* 1,517 in 79 vs
12-15; *Orius niger* 511 in 79 vs 29-56; *Teucriogethes obscurus* 475 in
71 vs 6-9; *Crambus nemorella* 321 in 53 vs 12-36). The other nine stay
below 100 reads everywhere, e.g. *Malvapion malvae* 15-30, *Meligethes
nigrescens* 19-42, *Hypera viciae* 7-32, *Empis prodromus* 5-8 -- in
samples whose dominant taxa differ completely. This is the pattern
barcode cross-talk within the run, or a shared contaminant, would
produce; it is also possible these are real, widespread visitors. The
leaked fraction is not constant: the copies of the four largest signals
are 0.004-0.02% of the source count, those of the four smaller dominant
species 0.8-11%, so if all of them are cross-talk, the smaller ones must
have their sources among the run's 65 other barcodes. The negative
control (or the run's other barcodes, to find the sources) is needed to
tell. Barcode 93, the run's negative control, answers part of this
(section "Negative control" at the end). The 5-read floor does not
separate them: *S. punctatonervosus* reaches 20-44 reads, and 11 of the
20 robust barcode_71 calls are in this shared set (53: 11 of 15; 79: 11
of 17; 86: 11 of 17), the same 11 species in each; before the deeper
hit lists 8 of 15, 5 of 7, 6 of 9, 6 of 11.

**Single-primer rebuild effect** (fixed `demux_incomplete.py`, 11
single-primer bins instead of 4; old outputs in
`results/_prefix_incomplete_backup/`): reads in single-primer OTUs went
up 1.5-2.4x (71: 196k -> 302k; 53: 258k -> 420k; 79: 372k -> 705k; 86:
255k -> 606k), but the per-sample species lists (named species, >=5
polished reads, all bins) barely moved: 71 and 53 unchanged, 79 gained
three *Lygus* species (all ambiguous with each other), 86 gained
*Hyadaphis passerinii* and *Hylaeus styriacus* and lost *Thrips flavus*.
The extra reads mostly add support to taxa the primer-pair bins already
found.

## One species under two names, and one misidentified reference (fixed 2026-12-07)

Found 2026-12-07 while summarising the field barcodes. `lca.py` takes
the LCA over every hit within the margin, so a naming problem in the
references pushes a call up the taxonomy, however good the match:

- **One species under two genus names.** NCBI holds the pollen beetle
  *Meligethes planiusculus* both under that name (taxid 421919, 12
  records within the margin of the top OTUs) and as *Afrogethes
  planiusculus* (taxid 2566235, 3 records); GBIF treats *Afrogethes
  planiusculus* as a synonym of *M. planiusculus*. The two lineages
  share only the family: 1,455,535 of barcode_53's 1,463,229
  family-Nitidulidae reads (99%; 86% of all its classified reads) have no
  other species within the margin. 1,100,207 of them are at >= 97%
  identity and would be called at genus or species. The same pattern,
  small: *Fabogethes* / *Meligethes nigrescens* (6-15 reads per barcode).
- **One misidentified reference.** OQ611368.1, "*Empis* sp. voucher
  ZFMK-TIS-2614652" (Empididae), matches barcode_86's hoverfly OTUs as
  closely as 49 *Eristalis tenax* records (Syrphidae), so they stop at
  order Diptera: 321,216 of 329,284 order-Diptera reads (98%; 17% of the
  barcode). By identity: 94,757 at >= 99% (would be *E. tenax*), 170,455
  at 97-99% (*Eristalis*), 56,004 below 97% (Syrphidae).

Checked over all OTUs at >= 99% identity held above species in
barcodes 71/53/79/86 (within-margin species sharing one epithet across
genera, or all but one of >= 10 hits naming one species): these two are
the only large cases (325,673 and 93,941 reads; the next largest,
*Myzus persicae* with one *M. mumecola* record in barcode_53, is 2,031).
Other patterns hold 44k reads above species in barcode_71 and 91k in
barcode_79, not examined here.

Rejected: letting the LCA tolerate one dissenting record among many. It
is general, but it also settles real near-ties by vote (mock
*Macroglossum stellatarum* with one *M. joannisi* record).

**Fix.** Two config-driven steps, applied in `lca.py` and in the same
way in `congener_check.py`:

- `taxonomy.gbif_accepted_names`: species names are mapped to GBIF's
  accepted names (`gbif_check.accepted_species`: exact species-rank
  matches within Insecta with status SYNONYM), for OTUs at >=
  `genus_identity` only, since below that names cannot change the call
  (1,328 names looked up, cached in
  `results/.gbif_cache/accepted_names.json`; 62 are GBIF synonyms). Two
  safeguards. A mapping that changes genus and epithet at once is not
  applied (`plausible_synonym`): GBIF maps *Brachycaudus helichrysi* to
  *Hyalopterus pruni*, two valid aphids, at 99% match confidence; this
  also blocks *Sussericothrips melilotus* -> *Sericothrips kaszabi* and
  *Chloroclystis ablechra* -> *Glaucoclystis immixtaria*. And accepted
  names merge but never split: GBIF puts *Phengaris arion* in *Maculinea*
  but keeps *P. teleius* in *Phengaris*, which turned a genus *Phengaris*
  call into family Lycaenidae in a first version. The call under NCBI's
  own names now stands where it is finer; on a tie the accepted name is
  used, so a species keeps one name. The congener check counts a hit as a
  congener if it shares the call's genus under either name (it found
  *Afrogethes canariensis* as the nearest congener of *M. planiusculus*).
- `taxonomy.exclude_accessions`: OQ611368.1 dropped from every hit list.
  The congener check still counts it toward the truncated-list test,
  since BLAST returned it.

Each OTU's new `name_notes` column lists the synonyms mapped and any
excluded record near its best hit.

Effect, reads whose call changed (all bins; before/after copies in
`results/_namefix_backup/`):

- barcode_53: 1,100,536. Family Nitidulidae -> genus *Meligethes*
  777,317, -> *M. planiusculus* 322,855.
- barcode_86: 320,813. Order Diptera -> genus *Eristalis* 170,631, ->
  *E. tenax* 94,581, -> family Syrphidae 55,468.
- barcode_71: 84; barcode_79: 164 (renames, plus small *Meligethes* and
  *Eristalis* signals).
- Mock: 5 reads. Two now name *Megachile pilidens* (*M. argentata*
  records are a GBIF synonym of it), which is now named to species in 6
  of 10 replicates instead of 4. Two 1-read *Seladonia* calls are now
  *Halictus* (GBIF includes *Seladonia* in *Halictus*; these are not
  *H. sexcinctus*, which is not in the pool). One *Eupeodes* read is now
  genus *Lapposyrphus*, GBIF's genus for *E. lapponicus*.

Names now follow GBIF where NCBI uses a synonym, e.g. *Crambus
lathoniellus* is reported as *C. nemorella*, *Fabogethes nigrescens* as
*Meligethes nigrescens*. Residual: where GBIF and NCBI disagree on a
genus, one taxon can still appear under both genus names (the mock
*Lapposyrphus* read; the other *Eupeodes* reads stay *Eupeodes* because
their hits also include unnamed *Eupeodes* records or *E. aberrantis*,
which GBIF keeps in *Eupeodes*).

## Outputs marked current without rerunning (2026-12-07)

`snakemake --touch` on every taxonomy output and cross-bin duplicate
table of barcodes 71/53/79/86 and mock01-10 (294 targets, 2,088 jobs),
after rerunning each job Snakemake gave its own reason for into a
scratch directory and comparing with the file on disk:

- `check_basecall_model` 53/79/86: the script was edited on 2026-10-06,
  after these checks ran. Rerun: identical `.ok` files.
- `length_gate` 71 (six bins): demux reran on 2026-11-30 for the
  single-primer rebuild, but the primer-pair bins were not re-gated.
  Re-gating reproduces the gated files exactly (decompressed content).
- `demux_incomplete` mock01-10: Snakemake's record held the pre-fix
  command (the fixed script had been run by hand on 2026-11-16). The
  current rule reproduces all 110 files exactly.
- `polish` 71 `LepiLuc` / `LCO_HCO`: last run 2026-08-31, before later
  polish changes. 7 and 3 reads, all singletons below `polish.min_reads`,
  so nothing is polished; the current script's output is byte-identical.
- `blast`: `-mt_mode 2`, see the threading section.

Every other job was flagged only because one of these was upstream. The
deleted temporary `input.fasta` files were regenerated first (a touch
cannot pass a missing temp file) and Snakemake removed them again.
Barcode 16 was left out: it was never fully processed. Afterwards,
`snakemake -n` on the same targets: nothing to be done.

## Untestable species calls: deeper hit lists and a GBIF fallback (2026-12-07/08)

35 species calls in barcodes 71/53/79/86 were untestable (201 polished
OTUs): 12 saturated (all 50 hits are the called species), 3 with the
list cut off inside the gap, 20 with no congener among the hits. Test:
their OTUs re-BLASTed with `-max_target_seqs 5000` (megablast; also
dc-megablast for the no-congener and cut-off ones), then the unchanged
`congener_check.py` on the deep lists. Accepted names were resolved only
for names in the call's genus or sharing its epithet (509 names, not the
8,000+ species in the lists). Runtime: ~1 min megablast, ~3 min
dc-megablast, ~7 min resolving the new accessions and names (one-time,
cached).

Result: 20 calls robust, 6 ambiguous, 9 still untestable.

- Robust, e.g. *Meligethes nigrescens* (*M. varicollis* 5.1-5.7%
  behind), *Acanthiophilus helianthi* (*A. brunneus* 5.3-5.6%),
  *Eupithecia distinctaria* (*E. nachadira* 3.8%), *Teucriogethes
  obscurus* (*T. nuragicus* 9.7%), *Anastrangalia sanguinolenta* (*A.
  reyi* 9.4%), *Cnephasia pasiuana* (*C. ecullyana* 6.3%); *Sideridis
  rivularis* and *Semiaphis dauci* (close congeners absent from Germany).
- Ambiguous: *Rhagonycha fulva* in all four barcodes (*R. lignosa*,
  recorded in Germany, 2.2% behind; one barcode_86 OTU ties it at 0%),
  *Lasioglossum pauxillum* (*L. fulvicorne* 0.6%), *Eristalis tenax* in
  barcode_79 (*E. rupium*, *E. horticola*, *E. obscura*, all recorded in
  Germany, 2.5-2.9% behind).
- Still untestable, each for a reason more hits cannot fix:
  *Malvapion malvae* (4 barcodes) is the only *Malvapion* species GBIF
  records in Germany, and the nearest other sequenced species of any
  genus is 6-9% away. *Pontoturania posterana* (4) has its close
  relatives in *Cochylis*, from which *Pontoturania* was split (*C.
  pallidana*, recorded in Germany, 1.9% behind), which a same-genus test
  cannot see; two North American *Zale* records (Erebidae) at 98-99% are
  almost certainly misidentified. *Mordella brachyura* (barcode_86, 16S
  bins): 8 other *Mordella* species occur in Germany, none with a
  sequence in the database.

The deep lists would also change a few calls if fed to `lca.py` (each
<= 15 reads): more than 50 records tie at the best identity, including
records of other hoverfly genera identical to *E. tenax* (*Allograpta*,
*Betasyrphus*, *Eristalinus*) and unidentified "Nitidulidae sp.
BOLD:AAH0069" records next to *M. nigrescens*. So deeper lists suit the
congener check (records of other genera are not congeners) but would
expose the LCA to more misidentified records.

**In the pipeline from 2026-12-08** (rules `untestable_otus`,
`deep_blast`, `congener_recheck`; `taxonomy.deep_max_hits: 5000`). Every
OTU the standard check leaves untestable is searched again: megablast for
all, dc-megablast as well for no-congener and cut-off OTUs (in the test,
7 of 41 such OTUs found a congener only through dc-megablast). The check
is repeated on the pooled lists for those OTUs only; every other OTU
keeps its standard-list label, and the LCA call keeps the 50-hit list.
Unlike the test, accepted names are resolved for every species in the
deep lists, so the labels are exact (about 27,500 GBIF lookups for
these 14 samples, one-time and cached, four at a time). New columns:
`congener_search` (standard or deep) and `genus_in_country` (the
fallback's evidence).

**GBIF fallback.** An OTU still untestable after the deep search is
labelled `no_congener_in_country` (robust) when GBIF records no other
species of the call's genus in the country, under every genus the call
has in NCBI or GBIF, and no hit of another genus within the 3% gap is
recorded in the country, unnamed, or unknown to GBIF. The second
condition stops the rule where a close relative sits in a genus the
species was split from. GBIF itself files *Pontoturania posterana* under
*Cochylis* (8 other species recorded in Germany, *C. pallidana* among
them, 1.9% behind), so it stays untestable either way. A single
in-country record of another species blocks the rule.

Per OTU, barcodes 71/53/79/86: 2,650 OTUs rechecked (2,319 saturated,
325 without a congener in the hits, 6 cut off inside the gap). Now 1,940
`clear_gap`, 492 `close_congener_in_country`, 51
`close_congener_absent_from_country`, 8 `close_unnamed_congener`, 6
`no_congener_in_country`, and 153 still untestable (115 of them
*Aeolothrips intermedius*, a thrips: no other *Aeolothrips* is
sequenced in the database, and GBIF records 12 more species in Germany).

Per call (named non-thrips species calls, >= 5 polished reads, as in the
table of the field-barcodes section): of the 35 untestable calls, 24 are
robust (the test's 20, plus *Malvapion malvae* in all four barcodes
through the fallback: no other *Malvapion* recorded in Germany), 6
ambiguous (as in the test), 5 untestable (*Pontoturania posterana* in
all four; *Mordella brachyura* in barcode_86, 8 other German *Mordella*
species, none sequenced). One robust call became ambiguous under the
rule then used: *Eupithecia distinctaria* in barcode_71 (33,171 reads).
177 of its 183 polished OTUs show a clear gap or only congeners absent
from Germany and one (5 reads) stays untestable, but 5 OTUs (65 reads,
0.2%) of the single-primer bin `CO1CFMRa_incomplete` have unnamed
*Eupithecia* BINs (BOLD:AAE0219, AAI5078, ACP6848) 1.9-2.9% behind, and
one ambiguous OTU made the call ambiguous. Under the majority-of-reads
rule of 2026-12-09 it is robust.

Mock community (no country, so no fallback): 82 OTUs rechecked; species
calls: *Bombus pascuorum* untestable -> ambiguous (a named congener
within the gap, country unknown), *Zodion cinereum* untestable -> robust.

Cost for the 14 samples: 1 h 39 min on 10 cores, including a network
outage that failed 12 rechecks (rerun). Deep BLAST took 44 job-minutes;
most of the rest was the one-time GBIF lookups, done by one job at a
time while later rechecks waited. A waiting recheck holds a core, which
kept 8-thread deep BLAST jobs from starting: a deep BLAST ran for only
44 of the 98 minutes between the first and the last, and in all 54 idle
minutes three or more rechecks held cores (fixed 2026-12-09, section
"Robustness class in the final table"). The deep lists take 67 MB
gzipped (`results/logs/blast_deep/`).

Flags only: no call, confidence tier or taxon summary changed (all 14
taxon summaries byte-identical). Nothing downstream read the labels at
first (`confidence_tier.py` passes `species_check` through unused); from
2026-12-09 `taxon_summary` turns them into a per-call class.

## Negative control (barcode 93) and decontamination (2026-12-08)

Barcode 93 is the negative control of the field run (identified by the
user, 2026-12-08). Every one of its 113,691 reads carries the field run's
ID (`docs/data_catalogue.md`), so it controls barcodes 71, 53, 79 and 86
only. The thesis reports this control as holding only *Lasioglossum
calceatum* and *Thrips tabaci*, at 10-20 reads per cluster. Run through
the whole pipeline (5 minutes):

- 89,551 reads (79%) are HymCOI/LepR1 primer dimers. They bin as that
  primer pair, but 88,985 are under 100 bp after primer trimming (the
  amplicon is 540-640 bp). The clusters the single-primer recovery makes
  of them (`LepR1_incomplete`, `HymCOIF_incomplete`, ~110-150 bp) read as
  the reverse complement of HymCOIF joined directly to LepR1, flanked by
  remnants of the native-barcode adapter (`CAGCACCT...`/`...AGGTGCTG`).
  21,755 reads (19%) carry no primer.
- 5,708 reads end in clusters; 289 of them (0.25% of all reads) have an
  insect hit. They form 216 clusters, 202 of them single unpolished
  reads, so most are named only to family (164) or order.
- As in the thesis: 11 halictid reads (single reads at 86-96% identity,
  mostly from the bee-specific HymCOI primers) and *T. tabaci* (8 reads,
  plus 7 named only *Thrips*).
- The insect reads are the run's own signals, a few reads each. Barcode
  79's *Stictopleurus punctatonervosus* (539,979 reads) put 10 reads into
  the control (0.002%) and 20-44 into each other field sample
  (0.004-0.008%). The control also holds reads named to the other
  samples' dominant families: Nitidulidae 7 (barcode 53 holds 1.48M
  nitidulid reads), Syrphidae 9, Cecidomyiidae 27, Rhopalidae 4 and
  Thripidae 41.
- Of the 19 species with >= 5 polished reads in all four field samples
  (the 17 named calls of the field-barcodes section plus *T. tabaci* and
  Cecidomyiidae sp. BIOUG32051-C01), 7 are named in the control at species or genus level (*S.
  punctatonervosus* 10, *T. tabaci* 8 + 7, *Orius niger* 4 + 3 *Orius*,
  *Tephritis* 8, *Acanthiophilus* 3, *Pontoturania* 3, *Crambus* 2).
  Where they are not the dominant species, the field samples hold 1-18
  times the control's count, most under 10. For the other 12 the
  control's reads stop at family, so it cannot speak to them. (Matched on
  species names alone, 16 of the 19 looked absent from the control. That
  was wrong: the control's single reads rarely reach species identity.)

**Decontamination, rule `decontam` (flags only).** The design written
before any control existed (never run) is replaced. It would have applied
one control to every barcode, including the mock and barcode 16 of other
runs; used the control's largest cluster in each primer bin as a read
floor; and flagged every taxon seen in the control in every sample,
whatever the counts, so a few leaked copies in the control would have
flagged barcode_86's 176,967 *Eristalis tenax* reads. Now
`config/samples.tsv` records each sample's `run_id` (from the read
headers: field run `9da85260...`, mock run `355a2151...`, barcode 16
`29dee564...`) and `sample_type` (field, mock, negative_control,
unknown), and a sample is compared only with its own run. Per taxon,
pooled per sample as in `taxon_summary`:

- `at_control_level`: fewer than `decontam.control_factor` (10) times the
  control's reads for the taxon: rows naming it or anything below it,
  and for a species also the control's reads named only to its genus.
  Family-level control reads are not attributed to a species or genus.
- `possible_crosstalk`: at most `decontam.crosstalk_fraction` (0.1%) of
  the taxon's largest count in another sample of the run (its own reads
  and those below it). Genus-only reads do not count here: barcode_53's
  780k reads named only *Meligethes*, mostly *M. planiusculus*, flagged
  *M. nigrescens* in the other samples in a first version.
- Runs without a control (mock, barcode 16) get `no_control` and neither
  flag: the cross-talk fraction was set from this run's control. A control
  itself gets `negative_control`. Both thresholds are provisional.

Result, `results/final/taxa_detected.tsv` (now one row per taxon per
field sample with the sample's metadata, 856 rows; the mock, the control
and barcode 16 are left out): flagged taxa 47 / 44 / 39 / 38 in barcodes
71 / 53 / 79 / 86, together 1,789 / 1,048 / 902 / 1,192 reads (0.04-0.14%
of each sample). Of the 19 shared species, 11 are flagged where they are
small: copies of species that dominate another sample as
`possible_crosstalk` (*E. distinctaria*, *M. planiusculus*, *Rhagonycha
fulva*, Cecidomyiidae sp. BIOUG32051-C01, *T. tabaci* in 71, *S.
punctatonervosus* also at control level), and *O. niger*, *Tephritis
neesii*, *P. posterana*, *A. helianthi* and *Crambus nemorella* (71) as
`at_control_level`. 8 pass in all four: *Malvapion malvae*, *Meligethes
nigrescens*, *Hypera viciae*, *Ozirhincus anthemidis*, *Eusphalerum
pallens*, *Teucriogethes obscurus*, *Nemophora cupriacella* and *Empis
prodromus*, at 5-47 reads each outside *T. obscurus*'s 475 in 71. For
these the control shows nothing at species or genus level and none of
the four samples is a large source, so this control cannot say whether
they are real, cross-talk from barcodes outside our four, or
contamination before PCR.

## Robustness class in the final table, and one lookup job at a time (2026-12-09)

**Per-call class.** `taxon_summary` now gives every species call a
`robustness` class from the `species_check` labels of its polished OTUs,
with `robust_reads`, `ambiguous_reads` and `untestable_reads` (the
polished reads behind each class) and `close_congeners` (the congeners
that make OTUs of the call ambiguous, with their state and smallest gap
behind the call, the 10 closest). `decontam` and `taxa_table` carry the
columns into `results/final/taxa_detected.tsv`. A call is robust when its
robust OTUs hold at least `confidence.min_reads_high` (5) polished reads
and at least as many as its ambiguous OTUs, or when it has robust OTUs
only; otherwise ambiguous if any OTU is; otherwise untestable. Untested
reads count for neither side. Robust labels: `clear_gap`,
`close_congener_absent_from_country`, `no_congener_in_country`.
Ambiguous: `close_congener_in_country`, `close_unnamed_congener`, and
`close_congener_country_unknown` (samples without a country: mock,
control; a close named congener cannot be ruled out) and
`close_congener_unverified` (none in the field samples). Placeholder
names and OTUs demoted by the range check get no class, and unpolished
OTUs (single raw reads) do not count.

**Why the majority of reads.** The OTUs of one species scatter around
the 3% gap: barcode_86 *Eristalis tenax*, bin `LCO_CFMRa`, holds 20,488
reads in OTUs with *E. gomojunovae* 2.78% behind and 2,603 in OTUs whose
nearest congener is 3.11% behind, so a large call always has OTUs on
both sides of the line. The earlier rule (one ambiguous OTU makes the
call ambiguous) let 65 reads overturn *E. distinctaria*'s 33,101. A rule
calling a species robust whenever its robust OTUs reach 5 reads was
tried and rejected: it made the largest ambiguous calls robust on their
stray OTUs, *S. punctatonervosus* in 79 (1,231 robust reads against
538,729 with an unnamed *Stictopleurus* sp. close behind), *E. tenax* in
86 (7,033 against 169,925), *Rhagonycha fulva* in 86 (14% of its reads
robust), *Orthops kalmii* (10%) and *Crambus nemorella* in 53/79/86
(16-36%).

Named non-thrips species calls with >= 5 polished reads, robust /
ambiguous / untestable:

| barcode | calls | one ambiguous OTU decides | robust OTUs >= 5 reads | majority of reads (adopted) |
|---|---:|---|---|---|
| 71 | 29 | 19 / 9 / 1 | 20 / 8 / 1 | 20 / 8 / 1 |
| 53 | 25 | 14 / 10 / 1 | 16 / 8 / 1 | 15 / 9 / 1 |
| 79 | 31 | 15 / 15 / 1 | 19 / 11 / 1 | 17 / 13 / 1 |
| 86 | 29 | 17 / 10 / 2 | 21 / 6 / 2 | 17 / 10 / 2 |

Newly robust under the adopted rule: *E. distinctaria* (71; 99.8% of its
robust and ambiguous reads robust), *Pinalitus cervinus* (53, 98%),
*Orius niger* (79, 97%) and *Atylotus rusticus* (79, 51%: 93 robust
reads against 90, borderline). The 17 named species found in all four
samples get the same class in each: 11 robust, 5 ambiguous (*Crambus
nemorella*, *Ozirhincus anthemidis*, *R. fulva*, *S. punctatonervosus*,
*Tephritis neesii*), 1 untestable (*Pontoturania posterana*).

Final table: 163 species rows in the four field samples, 91 robust, 44
ambiguous, 5 untestable and 23 without a class (placeholder names,
unpolished-only or range-demoted calls); of those passing
decontamination, 68 / 32 / 1 / 19. Every other column is unchanged (856
rows). An independent recomputation from the confidence tables agreed
for every species call of all 15 samples.

**One lookup job at a time.** `lca_assign`, `gbif_plausibility`,
`congener_check` and `congener_recheck` hold a lock on the shared cache
they fetch into, so jobs needing the same cache fetched one at a time
while the others waited holding a core (the 54 idle BLAST minutes
above). They now declare `resources: lookups=1`, and `taxonomy.smk` sets
the limit to 1 unless `--resources lookups=N` is given, so waiting jobs
queue in Snakemake without a core. Checked on a toy workflow: four
2-second jobs ran back to back with the limit and two at a time with
`--resources lookups=2`, while jobs without the resource ran alongside.
Resources are not part of Snakemake's code-change check, so nothing
reran. With the caches filled, a recheck of the largest bin takes 4 s.
