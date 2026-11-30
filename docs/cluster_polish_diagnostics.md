# Clustering/polish diagnostics (Phase 2.2)

Standalone validation of `cluster` + `polish` against real `barcode_71`
data before trusting them at production scale. As with
`docs/demux_diagnostics.md`, kept here because the findings generalize
beyond this one dataset/thesis.

## cd-hit vs. an alternative clustering tool

Tested whether `vsearch` (already a pinned dependency, purpose-built for
OTU clustering) would produce a cleaner first-pass clustering than
`cd-hit-est`. It did not, at matched nominal identity (0.93): default
`vsearch --cluster_fast` fragmented the same data into ~3x more clusters
(25,935 vs. 8,938) with a much smaller largest cluster (1,911 vs. 25,096
reads). Tools likely use different underlying identity definitions, so
"0.93" isn't the same effective stringency across them; vsearch's
defaults are also more commonly tuned for short, pre-dereplicated
Illumina data, not noisy non-dereplicated long reads. Conclusion: kept
cd-hit-est, per the existing project design. This is a real, checked
comparison, not an assumption — worth citing if the choice is
questioned.

## cd-hit's clustering is greedy, not optimal — and it matters for polishing

cd-hit-est assigns each read to the *first* cluster whose representative
it clears the identity threshold against, not necessarily the *closest*
one. Checked directly on two real clusters (25,096 and 2,287 reads):
minimap2's actual best-alignment target disagreed with cd-hit's
assignment for 60% and 22% of each cluster's reads respectively. This
doesn't mean cd-hit is "wrong" (both reads are still ≥93% similar to
their assigned cluster, by construction) — it means cd-hit's first-pass
partition has real imprecision at cluster boundaries, which any
downstream step that batches multiple clusters together has to account
for or risk quietly acting on it.

**What our per-cluster real-alignment check does and doesn't fix.** It's
tempting to describe this project as "not trusting cd-hit the way decona
does," but that overstates it -- worth being precise. cd-hit's
*partition* (which cluster a read nominally belongs to) is trusted
completely, unchanged, throughout this pipeline. What we added (the
"demoted" logic in `polish_clusters.py`) is a narrower, local check:
does a cluster's own assigned reads *at all* align, by real minimap2
alignment, to the representative cd-hit put them with -- checked in
total isolation from every other cluster, never in competition. That
catches cd-hit *overstating* a cluster's real support (a nominal 3-read
cluster where only 1 read actually aligns). It does **not** verify that
cd-hit's assignment was the *best* available one -- doing that would
require letting a read's alignment score against *other* clusters'
representatives influence anything, which is exactly the competitive,
multi-target alignment already shown to be unsafe (see above: 60% of
one cluster's reads aligned *better* elsewhere, and nothing in this
pipeline acts on that). So: full trust in cd-hit's partition, a local
floor on minimum real support, no check on global optimality. That's a
real but narrower guarantee than "we don't trust cd-hit's clustering,"
and decona has neither piece -- it trusts both the partition and the
reported cluster size at face value.

## Batched polishing: correctness fix required, not optional

Polishing thousands of clusters per bin with `medaka_consensus` run
separately per cluster is computationally intractable (~1-2s fixed
model-load overhead per invocation; `ZBJ_CFMRa` alone has ~5,800
clusters eligible for polishing). The natural fix — batch many clusters
into one `racon`/`medaka` call, since both tools support many
independent regions/contigs per invocation — is unsafe if done naively:
letting multiple clusters' representatives compete in one `minimap2`
alignment call lets reads get reassigned across clusters based on
minimap2's own best-match scoring rather than cd-hit's assignment
(direct consequence of the boundary imprecision above). Confirmed this
concretely before building around it: a naive batched alignment of the
two clusters above let reads cross-map between them at exactly the
rates predicted.

**Fix implemented** (`workflow/scripts/polish_clusters.py`): align each
cluster's reads against *only* that cluster's own representative (many
cheap, non-competing `minimap2` calls — negligible overhead, no model
to load), merge the already-correct alignment records, and only then
run one shared `racon` call and one shared `medaka` call per bin.
Correctness (no cross-cluster contamination) and tractability (8
expensive calls per barcode instead of tens of thousands) achieved
together, where the two naive alternatives only gave one or the other.

Two additional real failure modes found and fixed via full-scale testing
(783 real clusters, not just a small prototype):
- A cluster's cd-hit-reported size can overstate its *real* (minimap2-
  aligned) read support — e.g. a nominal 3-read cluster where only 1
  read actually aligned to its own representative. Such clusters are now
  demoted to unpolished pass-through *before* racon/medaka see them,
  based on real alignment counts, not cd-hit's nominal membership.
- `racon` can still silently drop a target from its output (observed:
  the single-real-read case above) rather than erroring. The script now
  detects this and falls back to the pre-racon draft for that one
  cluster instead of losing it or crashing the whole bin's run.

**A third failure mode found later, more serious than the two above: the
eligibility check verifies alignment *presence*, not *coverage*.** cd-hit-est
picks the longest cluster member as its representative by default, and its
identity metric is matches / length-of-shorter-sequence -- asymmetric, so a
single rare long outlier read can cluster together with many short,
legitimate reads while still clearing the identity threshold, purely because
the metric is computed relative to the *short* read's length each time. When
that happens, cd-hit's own representative pick is the long outlier, not a
sequence representative of the cluster's actual reads.

First found on a cluster from `LCO_CFMRa`'s *ungated* clustering (leftover
output from an earlier "do we even need the length gate" experiment, not
what production `cluster`/`polish` actually see): cluster 17, 8,058
members, 98.5% of them ~179-186nt, cd-hit's chosen representative 864nt,
member alignments covering only ~22% of that draft.

**Worth asking directly, since the real pipeline length-gates reads before
clustering: doesn't that make this moot?** Checked against the real
production gated `.clstr` files (`results/clusters/71/*/clustered.fasta.clstr`),
not assumed either way -- gating shrinks the problem, it doesn't remove it:

- **Tight-window bins** (per-amplicon `min`/`max` in `config.yaml`, e.g.
  `LCO_CFMRa`: 142-222bp) bound the outlier's length to the window's own
  span rather than eliminating it. Worst case found: cluster 33 -- **the
  largest cluster in the entire bin, 25,008 members** -- shortest member
  142nt, cd-hit's representative 217nt, 65% coverage. Real and
  substantial, hitting the dominant cluster, just less extreme than the
  ungated 22% case.
- **The 4 incomplete-extension bins** (`demux_incomplete.py`; no
  amplicon-specific window, only a loose 100-850bp sanity bound -- see
  `docs/demux_diagnostics.md`) have essentially nothing bounding this at
  all, since they share the same `cluster`/`polish` code path. E.g.
  `LCO1490_incomplete` cluster 5 (1,087 members): shortest 101nt,
  representative 789nt, 13% coverage -- as severe as the original ungated
  example, not a hypothetical.

So the fix is needed regardless of gating; gating changes the severity
distribution (bounded-but-real for the 8 tight bins, effectively unbounded
for the 4 loose-bound bins) rather than removing the failure mode. All 20
tested short member reads in the original cluster-17 example *did* align
under minimap2 (so the presence-only "mapped" check the demotion logic
above uses passed cleanly, no demotion) -- the CIGAR-derived reference
span was the only thing that revealed the gap. Downstream, an affected
cluster goes into racon/medaka polishing with a misleadingly long draft:
racon corrects the genuinely-covered region from real read votes, but the
unsupported remainder passes through unchanged from cd-hit's pick -- a
"polished" consensus that's part real correction, part silently-
fabricated, both carrying the same nominal confidence in the output.
Presence-only "mapped" is blind to this because a low-coverage alignment
still has `RNAME != "*"`.

**Fix**: stopped trusting cd-hit's own longest-member representative pick
for the polishing draft. `polish_clusters.py` now selects, per cluster, the
member whose length is closest to the cluster's *median* member length
(`median_length_member`), using the actual read sequence from the gated
FASTQ rather than cd-hit's `clustered.fasta` (which only contains the
longest-member pick, not arbitrary members) -- `--rep-fasta` was removed
from both the script and `rule polish` accordingly, since it's no longer
needed. A rare long outlier can no longer become the draft: it's just
another cluster member now, aligned like any other.

Validated post-fix on both cases: the ungated cluster-17 scenario (isolated
cluster + real reads, no downstream min-reads/subsample changes) and,
since that's not what production actually processes, the real *gated*
`LCO_CFMRa` cluster 33 above (25,008 members straight from
`results/clusters/71/LCO_CFMRa/clustered.fasta.clstr` and
`results/demux_gated/71/LCO_CFMRa.fastq.gz`). Both selected a 183-184nt
median-length draft instead of cd-hit's longer representative, medaka
processed the region cleanly at median depth 50 with no demotion, and the
polished output landed at 184nt -- in the legitimate window, not
mismatched to it.

## Root-cause fix: cd-hit's own alignment-coverage control (`-aL`)

The median-draft fix above is a downstream mitigation -- it picks a safer
draft *after* cd-hit has already clustered a length-mismatched outlier in
with everything else. Worth asking directly: why is cd-hit clustering them
together at all? Checked `cd-hit-est -h` rather than assuming: default
identity (`-G 1`, "global sequence identity") is

    number of identical bases in alignment / length of the SHORTER sequence

The longer sequence's own length never enters that calculation -- the
identity threshold is structurally blind to how much of the *longer*
sequence (the one that becomes the representative) the alignment actually
covers. cd-hit ships the fix for exactly this: `-aL` ("alignment coverage
for the longer sequence"), default `0.0` -- i.e. no constraint at all.
`cluster.smk` never set it. This isn't a limitation of cd-hit, it's a gap
in how this project was calling it. (`-aS`, the equivalent for the
*shorter* sequence, is redundant to set explicitly under default `-G 1`:
matches/length(shorter) >= the identity threshold already forces the
shorter sequence's own coverage to ~1.0 by construction of "global"
identity.)

**Tested directly against real data, both clustering stages:**

| stage | bin | before `-aL` | after `-aL 0.9` | cluster-count cost |
|---|---|---|---|---:|
| moderate (0.93) | `LCO_CFMRa` gated | largest cluster: n=25,008, 142-217nt, 65% coverage | split cleanly along real length modes; largest resulting cluster n=14,264, 180-200nt, 90% coverage | +1.3% (8,938 -> 9,054) |
| recluster (0.99) | `LCO_CFMRa` OTUs | worst multi-member OTU: 80% coverage (n=5); next: 84% (n=23) | worst: 96%; next: 97% | +0.1% (8,790 -> 8,799) |

Negligible cluster-count cost at both stages, and the previously-bloated
cluster splits exactly where it should -- along its own real length
sub-populations, not arbitrarily. `clustering.aL`/`clustering.recluster_aL`
(0.9 each) added to `config.yaml`, wired into both `cluster` and
`recluster` rules (`cluster.smk`).

**Does decona have this fix?** No -- checked directly against decona
source (`https://github.com/Saskia-Oosterbroek/decona`, file `decona`, all
four `cd-hit-est` invocations: moderate clustering, the 0.99 second-pass
clustering in both its polished/unpolished branches, and the final
cross-barcode OTU call). None set `-aL`, `-aS`, `-A`, or any other
alignment-coverage control. So decona has the same structural blind spot
at every one of its clustering stages, with no equivalent to the
downstream median-draft mitigation either (see above) -- likely a real,
unflagged contributor to whatever fraction of decona's own consensuses
mix a dominant sub-population with an unrelated-length outlier. Worth
stating for the framework write-up as a concrete point of departure, not
just "we changed some code."

## `-g 1` (exhaustive best-match): adopted, accuracy prioritized over speed

**Related but separate finding:** decona runs `-g 1` (exhaustive best-match:
compare each new sequence against *every* existing representative, not just
the first that clears threshold) at all four cd-hit-est calls; this
project's `cluster.smk` didn't set `-g` and got cd-hit's default `-g 0`
(greedy first-match). Same mechanism as "cd-hit's clustering is greedy, not
optimal" above -- `-g 1` reduces, not eliminates, that boundary imprecision.

**Correction to an earlier draft of this note.** A first attempt at timing
`-g 1` on the real `LCO_CFMRa` gated bin (53,328 reads, 9,054 `-g 0`
clusters) was killed after `ps` showed "14+ minutes" and reported as
infeasible ("two orders of magnitude slower"). That number was wrong: it
was cumulative CPU time across 4 threads, not wall-clock time -- 14 minutes
of 4-thread CPU time is only ~3.5 minutes of actual elapsed time, and the
job was killed roughly halfway to completion. Rerun to completion: **8m31s
real** for that bin, an 18x slowdown vs. `-g 0`'s 28s, not ~100x. Caught
only because the run was later let finish instead of trusted from a
partial kill -- worth flagging plainly since the wrong number briefly drove
the whole subsequent investigation (see the two rejected fixes below, both
motivated by treating `-g 1` as unusable).

**Real cost at full production scale, measured, not extrapolated:**
`ZBJ_CFMRa` (612,606 reads, the largest bin in `barcode_71`) took **3h11m12s
wall clock** with `-g 1` + `-aL 0.9`, vs. `-g 0`'s ~1,100s CPU (~5-6min
wall at 4 threads) for the same bin -- a real 33-38x slowdown, not
infeasible, just expensive. Watched live via cd-hit-est's own progress
checkpoints rather than guessed at: the per-read cost is highly
non-uniform, tracking cd-hit's internal length-compatible candidate
batches (a `-aL`-driven structural feature, not noise) -- some 40-80K-read
segments finished in under 2 minutes, one 2,583-read tail segment alone
took 54.5 minutes. Final cluster count (52,284) came out identical to
`-g 0`'s, though identical *counts* do not imply identical per-read
partitions (see the ground-truth comparison below).

**Is the imprecision `-g 1` would fix actually consequential, or mostly
noise-level ties?** Checked directly rather than assumed, since the
existing "60%/22% of reads disagree with minimap2's best match" finding
never measured magnitude. Sampled 3,000 real `LCO_CFMRa` reads (post-`-aL`),
found each one's true best-match cluster via minimap2 against all 9,054
representatives: 78% disagree with cd-hit's `-g 0` assignment. For 500 of
those, measured the actual identity gap between the assigned cluster and
the true best match: only 11% are noise-level ties (<0.5 point gap);
**half have a >=2 point gap**, worst cases up to 7 points (e.g. a read at
92% identity to its assigned cluster, 98% to the real best match). The
candidate clusters aren't reconciled at the 0.99 recluster stage either --
representative-to-representative identity between assigned and true-best
clusters is 87-96% in every case checked, nowhere near 99%. So a read
landing in the wrong moderate-stage cluster stays in the wrong OTU
permanently. Real, substantial, not noise.

**Three candidate fixes tried, all rejected on real evidence, cheapest
first:**

1. **minimap2-based reassignment** (align every read against all `-g 0`
   representatives, move it to whichever scores best). Validated against
   true ground truth: subsampled 5,000 real reads, ran true `-g 1` on that
   subsample (small enough to actually finish -- 10s, same 1,191 clusters
   as `-g 0` on that subsample), then compared. `-g 0` baseline matches
   true `-g 1` partition on 48.98% of reads. The reassignment approach
   matched only **38.56%** (using minimap2's own primary-alignment pick) or
   **33.28%** (re-ranking by identity instead) -- *worse than doing
   nothing*, under both variants. Root cause: cd-hit-est is a single-pass
   incremental algorithm (sorts longest-first, builds clusters as it goes);
   `-g 1` only changes tie-breaking among clusters that already exist at
   the point a given read is processed, so `-g 0` and `-g 1` partitions can
   diverge into genuinely different cluster *sets*, not just different
   routing through a shared one. Reassigning reads among `-g 0`'s already-
   fixed representative set can't recover a cluster that only exists in
   `-g 1`'s world -- that's not a tuning problem, it's the wrong operation.
2. **Length sub-binning** (split each bin into narrow length windows before
   clustering, so `-g 1` only has to search within a window, not the whole
   bin). Real win where it applies -- same 5,000-read subsample,
   sub-binned + `-g 1` per band matched the true `-g 1` partition on 52.86%
   of reads (vs. 48.98% baseline), in 6.6s total. But tested directly on
   the actual scale that matters, not assumed to generalize: both real
   bins checked (`LCO_CFMRa` full 53,328 reads, `ZBJ_CFMRa` 612,606 reads)
   have length distributions that are one smooth, densely-packed peak
   (e.g. `ZBJ_CFMRa`: 154-164nt, no gaps), not multiple separable
   populations. The dominant length band inherits 70-75% of the bin's
   total cluster count either way, so it inherits almost all of the
   original cost -- `-g 1` on `LCO_CFMRa`'s single largest band (40,040 of
   53,328 reads, 6,372 of 9,054 clusters) still didn't finish in 2 minutes.
   The apparent win on the 5,000-read subsample was an artifact of small
   absolute scale (that subsample's whole-set `-g 1` was already only 10s),
   not evidence of real separable structure -- worth flagging since it was
   initially reported as a genuine improvement before being checked at the
   scale that actually matters. Root cause `-g 1`'s cost responds to:
   sequence-content diversity among same-length reads (many closely related
   OTUs sharing short conserved k-mers), not length diversity -- so
   splitting by length doesn't address it when the bin's real problem is
   the former.
3. **`-g 1` alone**: not actually infeasible -- see the correction above.
   The "14+ minutes, killed" number that motivated trying the two cheaper
   fixes above was itself a measurement error (CPU-time/wall-clock
   confusion on a prematurely-killed run).

**A fourth check, run specifically to see whether the disagreement even
matters:** cross-referenced the 5,000-read ground-truth disagreement data
against true (`-g 1`) cluster size. Reads `-g 0` gets *right* skew heavily
toward small true clusters (median true-cluster size 6; 45.7% of correct
reads belong to true clusters of <=3 members -- 90.3% of all true clusters
in this data). Reads `-g 0` gets *wrong* skew the opposite way (median true
size 91; only 4.6% involve clusters of <=3 members). So the imprecision is
concentrated almost entirely in abundant taxa, not rare ones -- the
opposite of what would threaten presence/absence detection for
low-read-count taxa, which is what this project's incidence-based
statistics actually depend on. What it does cause: an abundant taxon gets
needlessly split into multiple redundant near-duplicate OTUs (confirmed:
even restricting to disagreements involving true clusters of >=20 members,
representative-to-representative identity is still ~90% median, so
recluster does not merge them back). Whether that inflates final reported
species richness depends on whether Phase 3's taxonomy assignment
recognizes both fragments as the same species at the comparison stage --
a concrete, cheap, checkable question for Phase 3, not resolved here.

**Decision: adopt `-g 1` at both clustering stages (`clustering.g: 1` in
config.yaml), accuracy prioritized over speed.** Made explicitly, not by
default -- the measured cost is real (a full 90-barcode run could plausibly
take days to weeks if bins comparable in size to `ZBJ_CFMRa` recur across
most barcodes and jobs run sequentially; unconfirmed whether `barcode_71`
is typical). Two things make that more tractable than a naive per-barcode
estimate suggests, and are worth acting on before the production run:

- **Barcode-level parallelism, not per-job threading.** Measured directly
  (same 5,000-read subsample, `-g 1` + `-aL 0.9`, `-T 1/2/4/6`): 22.2s /
  13.9s / 9.3s / 6.6s -- efficiency 100% / 80% / 59.5% / 55.8%. Scaling is
  clearly sub-linear and falls off hard past 2 threads for typical
  bin sizes (most of the 90x12 bin matrix is far smaller than
  `ZBJ_CFMRa`). cd-hit-est parallelizes the per-read candidate search, not
  across reads (inherently sequential processing order), so threading
  efficiency scales with how deep the candidate pool is at any given
  moment -- good for the one or two largest bins, poor for the rest. Given
  a fixed core budget, running many barcodes concurrently at low thread
  count should get more total work done per wall-clock hour than
  concentrating threads on one barcode at a time (4 single-threaded jobs
  finish 4 bins in the time 1 four-threaded job finishes one bin 2.38x
  faster) -- consistent with the existing plan (project notes:
  "Parallelise across barcodes locally with `--cores`"). Raised as a
  possible optimization (lowering `cluster`/`recluster`'s `threads:` from
  4 to 1-2 so Snakemake's scheduler can pack more concurrent barcode/bin
  jobs into the available cores) -- **decided against**: keeping
  `threads: 4` as-is. Recorded so a future session doesn't re-litigate
  this; the efficiency data above is still valid if it's worth revisiting
  once real production-run timing is in hand.
- **This dev workstation is not the target hardware.** BLACKBOX (the
  production machine) may have more cores to spread barcode-level
  parallelism across; its real core count should be checked before
  finalizing a time estimate for the full run.

Phase 3 remains the place to independently verify this was the right call:
once taxonomy assignment (LCA/BLAST) exists, check directly whether
`-g 0`-vs-true-best disagreement pairs resolve to the same species (in
which case the redundant-OTU cost was avoidable but harmless) or different
ones (in which case `-g 1` was worth adopting for a reason beyond
tidiness). Either way, the choice made here should be revisited with real
taxonomy evidence, not left as an assumption.

**Concretely, why cd-hit and minimap2 disagree on that single-real-read
cluster (462, `LCO_CFMRa`):** cd-hit accepted 2 of its 3 assigned reads
at >=93% identity to the representative; minimap2's default seeding
(`map-ont`, k=15) reported both as fully unmapped. Testing the exact
sequences directly: with more sensitive seeding (`-k8 -w1`) both *do*
align, but at only ~90.1% and ~90.2% identity (`de:f:0.0968` /
`de:f:0.0988`, minimap2's per-base divergence) -- clearly below cd-hit's
93%. Two separable effects, both real: minimap2's default seeding is
under-sensitive for amplicons this short (150-220bp; most of this
project's amplicons are in that range) and independently, cd-hit's fast
banded-alignment identity score measurably overestimates identity for
indel-heavy Nanopore reads relative to a full alignment. Both push the
same direction -- cd-hit's speed-oriented shortcuts are more permissive
than a careful alignment here -- which is exactly the gap the
real-alignment eligibility check exists to catch.

**How common this actually is, measured properly (not assumed from one
example).** An initial small test (74 reads, sampled evenly across
*cluster indices*) found zero difference between default and sensitive
seeding and looked like it disproved any real effect -- but that sample
was badly biased: sampling evenly across cluster indices massively
oversamples the long tail of trivial 1-2-read clusters and barely
touches the few large ones, since cluster-size distributions here are
extremely right-skewed. Redone properly with a uniform random sample of
5,000 *reads* (not clusters) directly from `LCO_CFMRa`'s full 53,328-read
pool -- which naturally weights by true cluster size, the right quantity
to estimate "what fraction of all reads are affected": **98.96% mapped
under default seeding, 100.00% under sensitive seeding -- 52 reads
recovered, a 1.04-point effect** (95% CI roughly 0.76-1.32%, n=5,000).

So: a real, reproducible, but modest effect -- not the "major, systemic"
framing floated earlier, and not the "zero effect" the first, biased
small sample suggested either. At full-bin scale (`ZBJ_CFMRa`: 617K
reads) ~1% is still several thousand reads getting a more accurate real-
support count, worth having fixed given the fix is free and safe, but
this should be described as a modest correctness improvement in any
writeup, not oversold as a major finding.

**Relevance to decona:** its own per-cluster alignment call is
`minimap2 -ax map-ont -k"$Kmer"` with `Kmer=15` as the script default --
the same default just measured here. The source manuscript's methods
don't mention overriding it. So decona very likely has the same ~1-point
effect on its own consensus-building, with no equivalent check to catch
it (see below) -- but "likely, by the same mechanism, at a similarly
modest rate" is the accurate claim, not "decona has a major short-
amplicon alignment problem." Worth stating plainly at that scale, not
inflated.

**Is a different aligner (not just tuned minimap2) worth it?** Checked
directly rather than assumed: pushed the same test to 15,000 reads (3x
the sample above) and `-k8 -w1` recovered 100% -- zero reads left
unmapped to even compare against `edlib` (a full edit-distance aligner
with no seeding step, so it can't have this failure mode at all). No
demonstrated remaining gap for a non-seed-based aligner to close, so not
worth the added dependency and departure from the field-standard tool,
at least for this bin (`LCO_CFMRa`, ~150-220bp). Not checked yet: the
longer bins (`LCO_HCO` ~700-800bp, `HymCOI_LepR1` ~540-640bp), though
longer sequences give minimap2 more seed opportunities by default and
so are less likely to need this at all. Revisit only if a concrete case
of `-k8 -w1` still failing turns up somewhere -- not worth preemptively
engineering around an unconfirmed problem.

## Is this a fix to decona, the tool this design is modeled on?

No — checked directly against decona's source
(`https://github.com/Saskia-Oosterbroek/decona`). decona runs
`minimap2`/`racon`/`medaka_consensus` once per individual cluster, in a
loop, with no batching at all:

```bash
racon -m 8 -x -6 -g -8 -w 500 -t "$MULTITHREAD" "${file}" align_"${file}".sam ref_"${file}"sta > polished_"${file}"sta
medaka_consensus -i "${fa}" -d "polished_${fa}sta" -o "consensus_medaka_${fa}" -t "$MULTITHREAD"
```

This means decona can never have the cross-cluster contamination problem
above — full per-cluster isolation is maximally safe by construction.

**Correction to an earlier draft of this note:** decona *does* have a
minimum-cluster-size gate (`-n`/`CLUSTERSIZE`, default 100 reads) applied
*before* the racon/medaka loop, via cd-hit's own `make_multi_seq.pl`
helper, which only writes out per-cluster files for clusters meeting
that minimum. So decona's per-cluster loop only ever runs on large
clusters by default, not on the full tens-of-thousands-of-clusters
population this project's bins produce -- the scalability story is
weaker than first claimed, once actually checked against source. The
source manuscript's methods don't mention overriding `-n` from its
default, so this gate was very likely active during the original runs
too.

That changes the likely explanation for the manuscript's own note
(Becker 2025): *"Re-clustering (r) and Medaka (M) were disabled, as they
had no effect on the output."* Two more-plausible explanations than pure
scale, neither confirmed: (a) with clusters already capped at 100 reads
via subsampling (`-R`) before racon builds a consensus, racon's own
majority-vote polish may already be near-ceiling accuracy for amplicons
this short (150-700bp, much shorter than decona/medaka's typical
genome-assembly use case), leaving medaka's additional neural-net
correction with little room to improve further; (b) even limited to
>=100-read clusters, the *count* of such clusters across many
barcodes x amplicons in a 69-plex run could still add up to enough
separate `medaka_consensus` calls (each with real fixed overhead) to
be impractically slow for their timeline. Not resolved without asking
the original authors or running decona ourselves (see below) -- don't
over-claim either explanation.

**Framing for the framework/publication:** this project follows decona's
algorithmic philosophy (moderate-identity cluster -> polish -> tight
re-cluster) while reimplementing the mechanics directly, specifically
because decona's literal implementation doesn't scale to the cluster
counts this kind of mixed-sample metabarcoding data produces. That's a
defensible, citable methodological choice now that it's checked against
source rather than assumed.

## Why not just use decona directly, given the CLUSTERSIZE default?

Worth asking directly: since `CLUSTERSIZE` already limits decona's
racon/medaka loop to large clusters, doesn't that solve the scalability
problem without needing a custom implementation? No -- it trades the
scalability problem for a worse correctness one, specific to this
project's stated design.

`make_multi_seq.pl` doesn't defer or flag clusters below `CLUSTERSIZE`,
it never writes them out at all -- they never reach consensus, BLAST, or
any output. At the default (100 reads), given this project's real
cluster-size distributions (e.g. `ZBJ_CFMRa`: only 1,692 of 51,373
clusters even reach 20 reads), that default would silently discard the
overwhelming majority of clusters -- not just singleton noise, but
plenty of real, moderate-abundance taxon detections. That's exactly the
premature, unjustified filtering `config["clustering"]["min_cluster_size"]`
is deliberately left `null` to avoid -- this project defers that call to
Phase 3's negative-control-derived noise floor rather than picking an
arbitrary number now. Using decona's default would mean adopting an
arbitrary, empirically unjustified cluster-size floor as a side effect
of tool choice, not a deliberate calibrated decision.

And lowering `-n` to avoid that (e.g. to match this project's own
`polish.min_reads: 3`) reopens the exact scalability wall that made
`CLUSTERSIZE=100` necessary in the first place -- decona's per-cluster
`medaka_consensus` loop was never designed to run tens of thousands of
times per bin. decona's architecture forces a binary choice between
*fast-but-silently-drops-most-real-data* and
*inclusive-but-impractically-slow*; this project's batched, per-cluster-
isolated design was built specifically to avoid having to make that
trade -- keep every cluster (down to singletons), defer the real-vs-
noise decision, and still finish in tractable time.

## Basecall model: resolved fast vs. SUP disagreement, added a standing check

LMU reported the sequencing was run with the SUP (super-accurate) model.
barcode_71's own read headers (`basecall_model_version_id=`) say
`dna_r10.4.1_e8.2_400bps_fast@v5.0.0` instead. Trusted the header —
machine-recorded per-read provenance over a secondhand verbal report,
which could reflect what was planned rather than what actually ran.
`config.yaml`'s `basecalling.model` and `polish.medaka_model` are set
accordingly (medaka has no versioned "fast" model for this chemistry,
only older unversioned `g615`/`g632` tags; used `g632` as the closer
approximation, not an exact match).

Added `check_basecall_model` (`workflow/scripts/check_basecall_model.py`)
as a rule gating the start of each barcode's pipeline: reads a sample of
that barcode's actual header-recorded model and fails loudly if it
doesn't match `config.yaml`'s assumption, rather than silently trusting
barcode_71's finding for all 90 production barcodes. LMU's SUP claim
could be correct for other batches/sessions — this catches a mismatch
per-barcode instead of assuming one global answer.

## Re-clustering at 0.99 (species-level resolution) — built and validated

The second clustering stage (`rule recluster`, `cluster.smk`): re-clusters
each bin's polished consensuses at `clustering.recluster_identity` (0.99).
This, not the moderate 0.93 raw-read stage, is the step meant to actually
resolve species identity — it runs on already error-corrected sequences, so
a tight threshold means something here that it couldn't for noisy raw
reads. Word length has to scale up with identity (cd-hit: 10-11 for
0.95-1.0, vs. 8 for the moderate stage's 0.90-0.95) — added
`clustering.recluster_word_length: 10` to config, a separate value from
the moderate stage's `word_length`, since the two stages need different
tuning.

**Prototype validation** (`LCO_CFMRa`, 8,857 consensuses): 8,857 in, 8,790
OTUs out — 24 multi-member OTUs, the rest singletons. One OTU absorbed 23
separate moderate-stage clusters into a single species-level call. This is
the mechanism working exactly as intended: cases where the moderate 0.93
stage split one real species into multiple pieces get correctly resolved
here.

**Full production run, all 12 bins (8 intended + 4 incomplete-extension):**

| bin | consensuses in | OTUs out | merged |
|---|---:|---:|---:|
| ZBJArtF1c_incomplete | 40,985 | 40,979 | 0.0% |
| ZBJ_mlCOIintR | 69,083 | 68,123 | 1.4% |
| ZBJ_CFMRa | 51,373 | 50,285 | 2.1% |
| LCO_mlCOIintR | 28,175 | 27,840 | 1.2% |
| LepiLucF_incomplete | 13,793 | 13,758 | 0.3% |
| LCO1490_incomplete | 9,161 | 9,160 | 0.0% |
| HymCOIF_incomplete | 8,106 | 8,094 | 0.1% |
| LCO_CFMRa | 8,857 | 8,790 | 0.8% |
| Ins_16S | 3,885 | 3,808 | 2.0% |
| HymCOI_LepR1 | 1,973 | 1,939 | 1.7% |
| LCO_HCO | 495 | 495 | 0.0% |
| LepiLuc | 85 | 85 | 0.0% |

Modest merge rates throughout (0-2.1%), consistent with the prototype:
the moderate stage already did most of the real work of grouping
same-species reads, so the tight stage is cleaning up the residual
edge cases, not doing the bulk of the species resolution itself.

## Resolved: unpolished sequences at the 0.99 re-clustering stage

Previously flagged as an open question (see prior draft of this section):
does an unpolished, noise-uncorrected pass-through sequence fail to merge
with an already-polished consensus of its true species at the tight 0.99
threshold, purely because its own uncorrected basecall noise pushes it
over 1% divergent? Checked directly against the real `LCO_CFMRa` OTU
output rather than guessing:

- All 24 multi-member OTUs in that bin are **100% polished** — none mix
  polished and unpolished sequences, none are all-unpolished.
- All 8,073 unpolished sequences in the bin are **complete OTU
  singletons** — not one merged with anything, polished or unpolished.

Confirms the concern precisely: unpolished sequences functionally cannot
consolidate with anything at this stage, including other unpolished
copies of the same true species. Mechanistically expected once you think
it through -- two independent noisy raw reads of the same true sequence
diverge from *each other* by roughly the sum of their individual error
rates, which routinely exceeds 1% even at decent per-read accuracy (recall
mean ~Q20 for this data, ~99% per-base accuracy per read -- two such reads
compared to each other, not to a corrected consensus, land close to the
edge of or past a 1% threshold).

**Implication for the conservative/liberal reporting split:** this is a
concrete, data-backed reason unpolished sequences need separate handling,
not just the abstract calibration argument from before. An unpolished
detection can never show up as OTU-level corroborating evidence for
another detection at this stage, by construction -- so treating unpolished
and polished detections as equally confident in a combined table would be
actively misleading, not just uncalibrated. Reinforces (doesn't just
repeat) the existing plan: conservative tier = polished-only re-clustering
run from the start (a genuinely separate DAG branch, not a post-hoc filter
on combined output, since a combined run could still let an unpolished
read merge into an otherwise all-polished OTU in bins where it happens to
land close enough); liberal tier = everything, clearly labeled.

## Phase 2.3: chimera removal (vsearch --uchime_denovo) — built, validated, real chimera-rate findings

Implemented `chimera_filter` (`workflow/rules/chimera.smk`): `vsearch
--uchime_denovo` on each bin's polished consensuses
(`results/consensus/{barcode}/{amplicon}.fasta`), between `polish` and
`recluster` -- `recluster` rewired to depend on the chimera-filtered output
(`results/consensus_clean/`), not the raw polished one.

**Placement, not incidental:** on polished consensuses (not raw reads), and
before the 0.99 recluster stage. `uchime_denovo` needs low-noise input to be
reliable -- raw ~1%-error Nanopore reads would produce spurious apparent
recombination breakpoints from basecall noise alone, and letting a chimera
through to `recluster` risks it influencing OTU formation (cluster
boundaries, representative picks) the same way `-aL` and `-g 1` already had
to fix for different causes. `recluster`'s own merge rate is small
(0.1-2.1% for most bins), so there's no efficiency argument for filtering
after it instead.

**Reference-free (`--uchime_denovo`), not `--uchime_ref`.** No external
reference database is used at all -- de novo detection checks whether a
sequence's two halves each match a *different, more-abundant sequence
within the same bin*, not a database. Given the sparse Madagascar
reference DB this project has, that's the right default (detection
doesn't depend on reference completeness); worth remembering when
interpreting results, since a bin's own chimera-detection quality depends
on having enough good candidate "parents" within itself.

**Abundance-weighted (`--sizein`).** Consensus headers already carry
`size=N` (real-read support count) from `polish_clusters.py`; reformatted
to a `;size=N` tag inline in the rule (not by editing `polish_clusters.py`,
which would have triggered another expensive polish re-run) so vsearch can
weight abundance when judging which of two candidate parents is more
likely real vs. which sequence is the (expected to be less-abundant)
recombinant. Stripped back out of final output IDs so downstream headers
match the existing convention.

**Full barcode_71 results** (chimera_filter + recluster re-run, all 12
bins, ~2 minutes total -- much cheaper than the clustering stage, since it
runs on consensus counts in the tens of thousands, not raw reads up to
612K):

| bin | consensuses | chimeras | rate | final OTUs |
|---|---:|---:|---:|---:|
| LCO_HCO | 496 | 42 | 8.5% | 443 |
| LCO_CFMRa | 9,054 | 400 | 4.4% | 8,531 |
| ZBJ_CFMRa | 52,284 | 3,583 | 6.9% | 47,888 |
| HymCOI_LepR1 | 1,974 | 678 | **34.3%** | 1,261 |
| ZBJ_mlCOIintR | 69,776 | 12,380 | 17.7% | 56,731 |
| LCO_mlCOIintR | 28,349 | 1,686 | 5.9% | 26,311 |
| LepiLuc | 87 | 6 | 6.9% | 81 |
| Ins_16S | 4,053 | 102 | 2.5% | 3,746 |
| ZBJArtF1c_incomplete | 50,483 | 7,214 | 14.3% | 42,846 |
| LepiLucF_incomplete | 15,939 | 2,889 | 18.1% | 12,884 |
| HymCOIF_incomplete | 10,194 | 1,378 | 13.5% | 8,650 |
| LCO1490_incomplete | 10,576 | 603 | 5.7% | 9,921 |

### `HymCOI_LepR1` outlier (34.3%): investigated, likely real, not a detection artifact

Ruled out the two obvious detection-artifact explanations with real data
before accepting the number:
- **Not explained by unpolished input.** `LepiLuc` (97.7% unpolished) and
  `LCO_HCO` (97.0% unpolished) have *higher* unpolished fractions than
  `HymCOI_LepR1` (92.5%) but much lower chimera rates (6.9%, 8.5%) --
  "mostly noisy raw-read input" doesn't track with the outlier.
- **Not explained by sequence length.** `LCO_HCO` is the longest amplicon
  (680-800bp, longer than `HymCOI_LepR1`'s 540-640bp) with a low rate --
  "longer sequence, more spurious breakpoints" doesn't track either.

Checked whether the calls themselves look like real signal instead:
- **Confidence scores are not borderline.** Median uchime score for
  `HymCOI_LepR1`'s flagged chimeras is 1.42 (max 54.3) vs. `LCO_HCO`'s
  0.54 -- well above vsearch's default threshold (minh=0.28), not
  threshold-hugging noise.
- **Abundance pattern matches real chimera biology.** Every flagged
  chimera is less abundant than its identified parent(s) (e.g. a size=6
  query with size=30/45 parents; a size=48 query with size=186/188
  parents) -- exactly the expected signature (a chimera forms
  occasionally as an artifact, so should never outnumber the genuine
  templates it recombined from). A handful of abundant sequences
  (size=186, size=188) recur as parents across *multiple independent*
  chimera calls -- expected if a few real, dominant templates are
  frequently involved in template-switching events; not the pattern
  random/spurious matching would produce.

**Mechanistic explanation, grounded in the actual PCR protocol** (already
documented in `docs/demux_diagnostics.md` from an earlier investigation,
reconnected here): the manuscript's own methods (p.20) describe three
genuinely separate PCR reactions pooled only after amplification --
`Hym-COI-F`/`Lep-R1` alone (15µl), the "Freising Primer Set" multiplex
(12µl: `LCO1490`, `HCO2198`, `ZBJArtF1c`, `mlCOIintR`, `CO1CFMRa`
together), and `Ins_F`/`Ins_R` alone (3µl, 1:10 diluted). `HymCOI_LepR1`
is amplified in its own isolated single-primer-pair tube, not the 5-primer
multiplex most other bins come from. With only two primers competing for
whatever they anneal to (not four other reverse primers as well), a
broad-target primer pair amplifying many different species' templates in
one tube across 45 cycles is a known chimera-promoting scenario (more
opportunity for template-switching between unrelated, competing
templates). Consistent, not proven beyond what the score/abundance checks
already show -- would need Phase 3 taxonomy (do the two identified
"parents" of a flagged chimera actually resolve to different species?) for
independent confirmation.

### The `*_incomplete` bins: partially explained, one confirmed exception

Three of the four incomplete-extension bins are elevated relative to most
intended-pair bins (13.5-18.1% vs. mostly 2.5-8.5%); the fourth
(`LCO1490_incomplete`, 5.7%) is not. Checked score distributions for
`ZBJArtF1c_incomplete` and `LepiLucF_incomplete` -- median ~0.53 and ~0.55,
similar to baseline intended-pair bins like `LCO_mlCOIintR` (~0.47), not as
dramatically elevated as `HymCOI_LepR1`'s. So the *confidence* evidence
here is weaker than for `HymCOI_LepR1` -- these calls look plausible, not
obviously borderline, but don't independently prove themselves the way
`HymCOI_LepR1`'s scores did. The abundance pattern (chimera less abundant
than parents) still held on spot-checks.

**Two different mechanisms likely apply, not one:**

1. **`HymCOIF_incomplete` (13.5%)** shares `HymCOI_LepR1`'s exact PCR
   context -- both come from the same isolated `Hym-COI-F` tube. Same
   explanation as above likely applies directly.
2. **`ZBJArtF1c_incomplete` (14.3%) and `LCO1490_incomplete` (5.7%)**: both
   forward primers (`ZBJArtF1c`, `LCO1490`) are confirmed members of the
   main 5-primer "Freising Primer Set" multiplex (not an isolated
   reaction) -- so mechanism (1) doesn't apply to either, yet one is
   elevated and the other isn't. The relevant candidate mechanism instead:
   these bins are, by construction (`demux_incomplete.py`), reads with a
   confirmed forward primer and no confirmed reverse-primer pairing --
   i.e. prematurely-terminated extension products. Classical PCR chimera
   formation literature identifies exactly this as one of the primary
   chimera-formation pathways: an incompletely-extended strand can act as
   a "mega-primer" on a *different* template in a later cycle, producing a
   genuine chimeric molecule. A population enriched for the
   incomplete-extension signature would plausibly also be enriched for
   real chimeras, independent of which PCR tube it came from. This is
   consistent with `ZBJArtF1c_incomplete`'s elevation but **does not
   explain why `LCO1490_incomplete` doesn't show the same pattern** --
   confirmed exception, not resolved. Left open rather than forced to fit;
   worth another look if it matters later (e.g. checking whether
   `LCO1490_incomplete`'s recovered reads differ systematically in
   position-window tightness or read-count from the other three).
3. **`LepiLucF_incomplete` (18.1%)**: primer-pool membership genuinely
   unconfirmed -- `LepiLucF`/`LepiLucR` (the `LepiLuc` bin's own dedicated
   pair) isn't named in the manuscript's three-pool quote at all. Neither
   mechanism above can be confidently assigned; the general
   incomplete-extension-as-precursor argument (2) plausibly still applies
   regardless of pool identity, but this is the least-confirmed of the
   four incomplete bins' explanations.

**Bottom line:** `HymCOI_LepR1`'s outlier status is well-supported by
independent evidence (scores, abundance pattern, real PCR-protocol
mechanism) and treated as real. The `*_incomplete` bins' elevated rates
are plausible and mechanistically grounded but not independently
confirmed to the same standard, and `LCO1490_incomplete` is a genuine,
unexplained exception to the pattern -- documented as such rather than
smoothed over. None of this blocks proceeding; revisit with Phase 3
taxonomy if these specific bins' chimera calls turn out to matter for
final conclusions.

## Header-loss bug in `chimera_filter`: found during Phase 3 decontam design, fixed, re-run

`chimera_filter`'s original final step (`sed -E 's/^(>[^;]+);size=[0-9]+/\1/'`)
was written on the assumption that vsearch's `--nonchimeras`/`--chimeras`
output would preserve each header's full description (`polished size=N` /
`unpolished size=N`) alongside the `;size=N` tag added for `--sizein`, and
would just strip the tag back off. It doesn't. Confirmed directly with a
tiny controlled vsearch run: `>cluster_1;size=9 polished size=9` in becomes
`>cluster_1;size=9` out -- vsearch's own FASTA writer silently drops
everything after a `;size=N` annotation. The old sed then stripped even
that, leaving every surviving OTU with a bare `>cluster_N` header --
**every bin's polished/unpolished status and real-read-support count was
lost immediately after chimera filtering, for the entire barcode_71 run**,
undetected because chimera_filter's own validation checked chimera-
detection correctness (nonchimera/chimera counts), not header survival.

Not caught earlier because nothing downstream needed that metadata yet --
`recluster` only uses sequences/IDs for clustering, and `cross_bin_dedup`
only uses sequences for alignment. It surfaced designing Phase 3 decontam,
which needs real read-support counts to build a negative-control noise
floor.

**Fix:** don't rely on the header surviving vsearch. Before tagging,
nothing changes; after vsearch runs, `workflow/scripts/
restore_chimera_headers.py` rebuilds each surviving/chimeric sequence's
full header by joining vsearch's output back against the pre-vsearch
`results/consensus/` file on cluster ID (`cluster_N`) -- which DOES survive
intact through vsearch, only the free-text description after the size tag
is lost. Applied to both `--nonchimeras` and `--chimeras` outputs.

**Verified on real data, not just a unit test.** Re-ran `chimera_filter` ->
`recluster` -> `cross_bin_dedup` for all 12 barcode_71 bins (the expensive
`cluster`/`polish` stages were untouched and reused). Every bin restored
100% of its headers with zero ID mismatches (e.g. `ZBJ_CFMRa`: 46892/46892
non-chimeras, 3467/3467 chimeras). Final OTU counts and cross-bin-dedup
pair count (581, vs. 580/505 from the earlier pre-fix runs) are unchanged
within normal variation -- confirms this was a pure metadata-loss bug, not
something that affected chimera detection, clustering, or dedup logic
itself.
