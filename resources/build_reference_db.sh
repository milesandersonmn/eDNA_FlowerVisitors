#!/usr/bin/env bash
# Build the versioned COI + 16S reference database (tracked script; the DB
# blob itself is gitignored). Record download date + source versions in
# docs/data_catalogue.md so the reference is reproducible.
#
# Scope is TAXONOMIC (Insecta -- matches the primer panel's target group),
# not geographic. This project spans both German and Madagascar sample
# sites, and NCBI's country metadata is too inconsistent to restrict on
# reliably -- so this pulls Insecta COI+16S broadly and leaves geographic
# plausibility as a per-sample downstream check in taxonomy.smk (range data
# against each sample's actual site), rather than a DB-build-time filter.
# Sized this before committing to it: ~3.0M COI + ~49K 16S records at
# barcode length (200-1000bp / 100-600bp; mitogenomes/genomes excluded) --
# roughly 2-4GB as a BLAST db, not the "huge" it might sound like.
#
# Source: NCBI nucleotide via E-utilities, not BOLD -- BOLD's current API
# (v4) wasn't reachable/verified at the time this was written. Raw GenBank
# submissions are NOT species-verified the way BOLD's vouchered barcodes
# are -- a known quality gap, revisit if it causes LCA misassignment
# (taxonomy.smk's synonym resolution / range-plausibility steps provide
# some downstream sanity-checking, but aren't a substitute for curation).
set -euo pipefail

EMAIL="${NCBI_EMAIL:?set NCBI_EMAIL to the contact address for NCBI E-utilities}"
API_KEY="${NCBI_API_KEY:-}"

OUTDIR="resources/reference_db"
RAWDIR="$OUTDIR/raw"
BLAST_ENV="edna-blast"

mkdir -p "$OUTDIR"

echo "== fetching Insecta COI + 16S from NCBI nucleotide =="
api_key_args=()
[ -n "$API_KEY" ] && api_key_args=(--api-key "$API_KEY")
python3 resources/build_reference_db.py \
    --outdir "$RAWDIR" \
    --email "$EMAIL" \
    "${api_key_args[@]}"

echo "== combining markers into one FASTA =="
cat "$RAWDIR"/COI.fasta "$RAWDIR"/16S.fasta > "$OUTDIR/coi_16s.fasta"

echo "== building BLAST database =="
if command -v makeblastdb >/dev/null 2>&1; then
    MAKEBLASTDB=(makeblastdb)
else
    if ! conda env list | grep -q "^$BLAST_ENV "; then
        conda env create -f workflow/envs/blast.yaml -n "$BLAST_ENV"
    fi
    MAKEBLASTDB=(conda run -n "$BLAST_ENV" makeblastdb)
fi
"${MAKEBLASTDB[@]}" \
    -in "$OUTDIR/coi_16s.fasta" \
    -dbtype nucl \
    -parse_seqids \
    -out "$OUTDIR/coi_16s"

echo "== recording provenance in docs/data_catalogue.md =="
python3 resources/record_reference_db_provenance.py \
    --summary "$RAWDIR/fetch_summary.json" \
    --catalogue docs/data_catalogue.md

echo "== done: $OUTDIR/coi_16s.* =="
