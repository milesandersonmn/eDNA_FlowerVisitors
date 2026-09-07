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
