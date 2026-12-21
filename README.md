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

# get the reference database (once; 0.5 GB from this repo's GitHub release)
resources/fetch_reference_db.sh

# once the reads are linked (below): check each file's run ID and barcode
# against config/samples.tsv
python3 resources/check_reads.py

# build the per-rule environments, then dry-run to check the job list
snakemake --use-conda --conda-frontend conda --conda-create-envs-only --cores 1
snakemake --use-conda --conda-frontend conda -n

# run; re-run the same command to resume after an interruption
snakemake --use-conda --conda-frontend conda --cores 28 --keep-going --rerun-incomplete
```

Inputs the repo does not hold (see `docs/data_catalogue.md`): one reads file
per barcode as `resources/reads/{barcode}.fastq.gz`, named as in
`config/samples.tsv`, and the BLAST reference database in
`resources/reference_db/`. `resources/fetch_reference_db.sh` downloads the
database the pipeline was validated with (NCBI only, built 2026-09-07)
from this repository's GitHub release (config `reference_db_release`) and
checks every file against `resources/reference_db.sha256`; a copy made by
hand can be checked the same way (`cd resources/reference_db && sha256sum
-c ../reference_db.sha256`). Don't run `resources/build_reference_db.sh`
again: a new build fetches a newer NCBI snapshot, and all samples must be
searched against the same references.
Only barcodes with a reads file are analysed, minus those marked `skip=yes`.
`--conda-frontend conda` is needed wherever mamba 2 is installed:
Snakemake 7.32 can't create its environments with it ("Non-conda folder
exists at prefix"). The production run on BLACKBOX, step by step with its
checks, is in `docs/production_run.md`.

There is no cluster: jobs run in parallel on one machine. One field barcode
takes about 250 CPU-hours, two thirds of it in cd-hit clustering
(`-g 1`, see `docs/cluster_polish_diagnostics.md`), so the main run's 69
barcodes (48 field samples, the control, and 20 samples of another study
processed only as crosstalk sources) take roughly 3.5 weeks on 32 cores.
