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
cat "$RAWDIR"/COI.fasta "$RAWDIR"/16S.fasta > "$OUTDIR/coi_16s.raw.fasta"

echo "== deduplicating by accession (COI/16S queries can overlap on records =="
echo "   annotated with both, e.g. mitogenome fragments -- confirmed on a real"
echo "   run: 8 duplicate ids out of 3,034,276, makeblastdb -parse_seqids"
echo "   requires unique ids and errors out otherwise) =="
python3 - "$OUTDIR/coi_16s.raw.fasta" "$OUTDIR/coi_16s.fasta" <<'PYEOF'
import sys
seen = set()
n_in = n_out = 0
with open(sys.argv[1]) as fin, open(sys.argv[2], "w") as fout:
    write = False
    for line in fin:
        if line.startswith(">"):
            n_in += 1
            seq_id = line[1:].split()[0]
            write = seq_id not in seen
            seen.add(seq_id)
            n_out += write
        if write:
            fout.write(line)
print(f"  {n_in} records in, {n_out} out ({n_in - n_out} duplicates dropped)", file=sys.stderr)
PYEOF
rm -f "$OUTDIR/coi_16s.raw.fasta"

echo "== building BLAST database =="
# `conda` itself (not just makeblastdb) needs to be resolvable -- confirmed
# on a real run: `conda env list`/`conda run` failed with "command not
# found" even though conda.sh had been sourced, because that only defines a
# shell FUNCTION, not a PATH entry, and subprocesses don't inherit it. Look
# in the usual install locations rather than hardcoding one machine's path
# (this needs to also work unmodified on BLACKBOX).
if ! command -v conda >/dev/null 2>&1; then
    for base in "$HOME/miniconda3" "$HOME/anaconda3" "$HOME/miniforge3" /opt/conda; do
        if [ -x "$base/condabin/conda" ]; then
            export PATH="$base/condabin:$base/bin:$PATH"
            break
        fi
    done
fi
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
