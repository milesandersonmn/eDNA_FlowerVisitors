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
# create the top-level environment (Snakemake 7.32, not 8)
conda env create -f environment.yml
conda activate edna-reanalysis

# build the per-rule environments, then dry-run to check the job list
snakemake --use-conda --conda-create-envs-only --cores 1
snakemake --use-conda -n

# run; re-run the same command to resume after an interruption
snakemake --use-conda --cores 28 --keep-going --rerun-incomplete
```

Inputs the repo does not hold (see `docs/data_catalogue.md`): one reads file
per barcode as `resources/reads/{barcode}.fastq.gz`, named as in
`config/samples.tsv`, and the BLAST reference database in
`resources/reference_db/`. Copy the database from the existing build
(NCBI only, 2026-09-07; md5 in `docs/data_catalogue.md`) rather than
running `resources/build_reference_db.sh` again: a new build fetches a
newer NCBI snapshot than the one the pipeline was validated against, and
all samples must be searched against the same references.
Only barcodes with a reads file are analysed, minus those marked `skip=yes`.
Snakemake 7 builds the per-rule environments with mamba; without it, add
`--conda-frontend conda`.

There is no cluster: jobs run in parallel on one machine. One field barcode
takes about 250 CPU-hours, two thirds of it in cd-hit clustering
(`-g 1`, see `docs/cluster_polish_diagnostics.md`), so the main run's 49
barcodes take roughly 2.5 weeks on 32 cores.
