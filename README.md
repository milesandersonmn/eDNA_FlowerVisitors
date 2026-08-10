# Flower-Visitor eDNA Metabarcoding — Reanalysis

Reanalysis of the Nanopore eDNA data from Becker (2025), with a corrected,
reproducible pipeline (per-amplicon clustering, consensus polishing, chimera
removal, LCA taxonomy) and a sensitivity analysis of the original conclusions.

See `docs/project_outline.md` for the full plan.

## Repository layout

- `config/`     — all tunables, the sample sheet, primers (source of truth)
- `workflow/`   — the Snakemake pipeline (Phases 2–3)
- `resources/`  — pipeline inputs (**gitignored**; populated from archive)
- `results/`    — pipeline outputs (**gitignored** except `results/final/`)
- `analysis/`   — statistics & figures (Phase 5), consumes `results/final/`
- `docs/`       — outline, data catalogue, comparison report

## Data

Raw reads and references are **not** in this repo. Their canonical archive
paths, checksums, and provenance (basecaller model/version, chemistry, kit)
are recorded in `docs/data_catalogue.md`. `resources/reads/` holds symlinks
into the archive.

## Running

```bash
# create the top-level environment
conda env create -f environment.yml
conda activate edna-reanalysis

# dry-run to check the DAG
snakemake --use-conda -n

# run (cluster: add a --profile pointing at your SLURM config)
snakemake --use-conda --cores 8
```

The pipeline fans out per barcode × amplicon, so on a cluster the wall-clock
is roughly one barcode's runtime rather than ninety.
