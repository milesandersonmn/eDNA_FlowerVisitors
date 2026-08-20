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
What it doesn't solve is scale: calling the full `medaka_consensus`
wrapper once per cluster, with no visible minimum-cluster-size gate, is
exactly the scalability wall this project's batched design avoids. This
plausibly explains a concrete detail in the source manuscript (Becker
2025): *"Re-clustering (r) and Medaka (M) were disabled, as they had no
effect on the output"* — decona's own architecture would make enabling
medaka on a mixed-metabarcoding dataset with tens of thousands of small
clusters impractically slow. Not confirmed as their literal reasoning,
but consistent with decona's confirmed source behavior.

**Framing for the framework/publication:** this project follows decona's
algorithmic philosophy (moderate-identity cluster -> polish -> tight
re-cluster) while reimplementing the mechanics directly, specifically
because decona's literal implementation doesn't scale to the cluster
counts this kind of mixed-sample metabarcoding data produces. That's a
defensible, citable methodological choice now that it's checked against
source rather than assumed.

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

## Open question: unpolished clusters at the 0.99 re-clustering stage

Clusters below `polish.min_reads` (and any demoted for insufficient real
alignment support) pass through as their raw, unpolished cd-hit
representative — tagged `unpolished` in the output fasta header, not
dropped, consistent with deferring the real-vs-noise call to Phase 3's
`clustering.min_cluster_size` (set from the negative control).

Not yet resolved: whether these unpolished, noise-uncorrected sequences
should be re-clustered at the same strict 0.99 threshold as polished
consensuses once Phase 2.2's re-clustering step is built. A raw
singleton's own basecall noise could plausibly exceed 1% divergence from
an already-polished consensus of its true species, causing it to fail
to merge even when it should — inflating apparent rare-taxon OTU counts
for exactly the low-coverage detections eDNA is meant to be sensitive
to. The `polished`/`unpolished` tag already in each header keeps this
adjustable later (e.g. looser matching for tagged-unpolished sequences)
without re-deriving anything. Worth checking empirically once
re-clustering exists, not deciding blind now.
