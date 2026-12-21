# Production run on BLACKBOX

The procedure for the full run of the main sequencing run
(`20250910_DNA_Schaefer_Annalena_69plex`, barcodes 25-93) on BLACKBOX,
from an empty folder to the final table. Follow the steps in order. Where
a step says **STOP**, report to the project lead and wait for an answer
before going on. Keep a dated log of what you do, the versions and
numbers you see, and every problem, in `results/production_run_log.md`
(not tracked by git); the reports to the project lead come from it.

## The run

- 69 barcodes from one flow cell (run ID `9da85260-6171-44d9-9bf9-dd393627d51e`):
  - 48 field samples (`sample_type` `field`): these are the results;
  - negative control 93;
  - 20 samples of another study, barcodes 31-50 (`other_study`):
    processed only as possible sources of barcode crosstalk for rule
    `decontam`, never reported.
- Result: `results/final/taxa_detected.tsv`, one row per taxon per field
  sample, with contamination flags.
- Size: 17,902 Snakemake jobs; about 250 CPU-hours per field barcode, two
  thirds of it in cd-hit clustering; about 3.5 weeks on 28 cores; up to
  about 350 GB of disk.
- The pipeline was validated on the development workstation on barcodes
  53, 71, 79, 86 and 93 (and a mock community). This run must reproduce
  that setup exactly: same code, same tool versions, same reference
  database. `resources/workstation_otus.tsv` fingerprints the workstation's
  OTU files for those five barcodes; `resources/compare_otus.sh` compares
  this machine's against them.

## Ground rules

- BLACKBOX is shared. Use at most `--cores 28`, run Snakemake under
  `nice`, and never touch other users' processes or files.
- Change nothing that decides the results: `config/`, `workflow/`
  (including `workflow/envs/`) and `resources/*.tsv`, `*.sha256`. Never
  lower cd-hit's exhaustive search (`-g 1`) or a rule's `threads:` to save
  time: the runtime is known and accepted. Editing any of these files
  while the run is going also makes Snakemake redo every finished job
  that depends on them. When something looks wrong, **STOP** and report
  instead of working around it.
- One exception, before the first Snakemake command only: if the project
  lead provides an NCBI API key, set it as `ncbi.api_key` in
  `config/config.yaml`. Never commit it.
- Never rebuild the reference database (`resources/build_reference_db.sh`)
  and never add other references: `resources/fetch_reference_db.sh` gets
  the validated one.
- Keep `polish.use_gpu: false`. The GPU path for medaka has never been
  run, and nothing limits how many medaka jobs would share the GPU.
- Never delete or move anything under `results/` or `.snakemake/` (that is
  what lets an interrupted run resume), and never run Snakemake with
  `--forceall`, `--forcerun`, `--touch` or `--delete-all-output`.
  `--unlock` only as described in step 10.
- Don't commit or push anything from BLACKBOX.

## 1. Check the machine

```bash
hostname; nproc; free -g; uptime; who
df -h "$HOME"     # and any other disk that could hold the run
for url in https://github.com https://eutils.ncbi.nlm.nih.gov/entrez/eutils/einfo.fcgi \
           https://api.gbif.org/v1/occurrence/search?limit=1; do
    curl -s -o /dev/null -w "%{http_code} $url\n" "$url"; done
for base in "$HOME/miniforge3" "$HOME/miniconda3" "$HOME/anaconda3" /opt/conda; do
    [ -x "$base/bin/conda" ] && echo "conda: $base"; done
```

Needed: at least 32 cores (the run takes 28); a disk with at least 400 GB
free for the repository folder; `200` from all three web addresses (the
taxonomy steps look names up at NCBI and GBIF while they run); a conda
installation. **STOP** if any of these is missing, if the machine is
already busy with other heavy work (`uptime` load near the core count),
or if it's unclear which disk to use.

## 2. Get the code

In a folder on the disk chosen in step 1:

```bash
git clone https://github.com/milesandersonmn/eDNA_FlowerVisitors.git
cd eDNA_FlowerVisitors
git log -1 --format='%h %ad %s' --date=short
mkdir -p results
```

Every later command runs in this folder. Start the log
(`results/production_run_log.md`) with the date, the machine facts from
step 1, the folder and the commit.

## 3. Conda and Snakemake

```bash
CONDA_BASE=...   # the conda folder found in step 1
cat > results/env.sh <<EOF
export PATH="$CONDA_BASE/bin:\$PATH"
export SNAKEMAKE="$CONDA_BASE/envs/edna-reanalysis/bin/snakemake"
EOF
source results/env.sh
conda env create -f environment.yml
"$SNAKEMAKE" --version    # must print 7.32.4
```

Every new shell needs `source results/env.sh` first. If the environment
was created somewhere else (`conda env list` shows where), correct the
path in `results/env.sh`. Every Snakemake command with `--use-conda` also
takes `--conda-frontend conda`: Snakemake 7.32 can't create its
environments with mamba 2, which conda installations now often include.

## 4. Reference database

```bash
resources/fetch_reference_db.sh
```

It downloads 0.5 GB from the repository's GitHub release, unpacks 3.4 GB
into `resources/reference_db/` and checks all 11 files against
`resources/reference_db.sha256`. It must end with `every file checked`.
An interrupted download resumes when run again. **STOP** on any other
failure.

## 5. Reads

The pipeline reads one gzipped FASTQ per barcode,
`resources/reads/{barcode}.fastq.gz` (e.g. `resources/reads/71.fastq.gz`;
a symlink is fine), for all 69 barcodes 25 to 93. The project lead says
where the files are; ask if you don't know. They usually come as one
`barcodeNN.fastq.gz` per barcode:

```bash
mkdir -p resources/reads
for n in $(seq 25 93); do
    ln -s /path/to/files/barcode$n.fastq.gz resources/reads/$n.fastq.gz
done
```

If a barcode comes as a folder of several files instead (e.g.
`fastq_pass/barcode71/*.fastq.gz`), join them into one: gzip files can be
concatenated (`cat fastq_pass/barcode71/*.fastq.gz > resources/reads/71.fastq.gz`).

Then check every file against `config/samples.tsv`:

```bash
python3 resources/check_reads.py | tee results/check_reads.txt
```

It reads every file in full (about 25 seconds per GB on one core, eight
files at a time) and must end with `69 files: 0 with problems`, with the
line `run 9da85260: 69 of its 69 samples.tsv rows linked, negative
control: 93`. The run IDs of most barcodes were taken from the thesis,
not from their reads, and rule `decontam` groups samples by run ID, so a
mismatch matters. **STOP** on any problem; never edit `samples.tsv` to
make the check pass.

## 6. Per-rule environments

```bash
"$SNAKEMAKE" --use-conda --conda-frontend conda --conda-create-envs-only --cores 1
for d in .snakemake/conda/*_/; do
    ls "$d/conda-meta" | grep -oE '^(vsearch|python|medaka|cd-hit|racon|minimap2|blast|cutadapt)-[0-9][^-]*' \
        | tr '\n' ' '; echo; done
```

Four environments, with exactly these versions of the listed tools (the
Python inside the cutadapt and medaka environments may differ):

| environment | versions |
|---|---|
| BLAST | blast 2.15.0 |
| cutadapt | cutadapt 4.8 |
| clustering and polishing | cd-hit 4.8.1, minimap2 2.17, racon 1.4.20, medaka 1.11.3, vsearch 2.29.1 |
| taxonomy scripts | python 3.14.7 |

**STOP** if any listed tool has another version.

## 7. Dry-run

```bash
"$SNAKEMAKE" --use-conda --conda-frontend conda -n > results/dryrun.txt 2>&1
sed -n '/^Job stats:/,/^$/p' results/dryrun.txt | head -25
```

It must list 17902 jobs in total, among them `taxon_summary` 69,
`decontam` 48 and `taxa_table` 1. **STOP** otherwise.

## 8. Trial run: barcode 93

The negative control is the smallest barcode. Running it alone first
tests every per-sample step on this machine before the long run:

```bash
nice -n 10 "$SNAKEMAKE" --use-conda --conda-frontend conda --cores 28 --keep-going \
    results/taxonomy/93/taxon_summary.tsv > results/trial_93.log 2>&1; echo "exit $?"
resources/compare_otus.sh 93
```

Expected: exit 0, and `19 files: 19 same, 0 different, 0 missing`, i.e.
clustering, polishing and chimera removal reproduce the workstation's
OTUs byte for byte. The trial also runs BLAST and the taxonomy steps for
barcode 93; they look names up live at NCBI and GBIF, so with identical
OTUs any difference from the workstation's taxonomy comes from updates
there.

**STOP** here in any case: report steps 1-8 (commit, machine, tool
versions, read check, job count, the trial's run time and comparison,
any `DIFFERS` lines) and wait for the go-ahead before step 9.

## 9. Full run

```bash
source results/env.sh
setsid nohup nice -n 10 "$SNAKEMAKE" --use-conda --conda-frontend conda --cores 28 \
    --keep-going --rerun-incomplete >> results/snakemake_run.log 2>&1 < /dev/null &
```

`setsid nohup` keeps it running after the shell or the login ends. A
minute later, check it started (`pgrep -af "snakemake --use-conda"`,
`tail results/snakemake_run.log`) and log the start time and process ID.
It continues with barcode 93's finished work and runs the rest: about
3.5 weeks. Never start a second Snakemake in this folder while one runs.

## 10. While it runs

Check once a day:

```bash
pgrep -af "snakemake --use-conda" | head -2                 # still running?
grep -E "steps \([0-9]+%\) done" results/snakemake_run.log | tail -1
grep -c "^Error in rule" results/snakemake_run.log           # failed jobs
ls results/taxonomy/*/taxon_summary.tsv 2>/dev/null | wc -l  # barcodes done, of 69
df -h .
```

- **Failed jobs.** With `--keep-going` the other jobs carry on. For each
  `Error in rule` block, log the rule, its wildcards and the log file it
  names, read that log, and **STOP** to report (the run keeps going
  meanwhile). Don't change code or configuration to get past it.
- **Slow jobs are normal.** cd-hit on the largest bins can run for more
  than a day (one bin of 1.0 million reads took 37 hours on the
  workstation).
- **The run stopped** (reboot, crash, killed): start it again with the
  command of step 9. Finished work is kept, and `--rerun-incomplete`
  redoes the jobs that were cut off. If Snakemake reports that the
  directory is locked and `pgrep` shows no Snakemake running, run
  `"$SNAKEMAKE" --unlock` once, then start it again.
- **Stopping it on purpose** (e.g. the machine is needed): `kill -INT`
  the Snakemake process ID; it ends the running jobs, and step 9 resumes
  later.
- **Disk:** if free space falls below 50 GB, **STOP** and report.

## 11. When it finishes

```bash
tail -3 results/snakemake_run.log     # ends with "17902 of 17902 steps (100%) done"
wc -l results/final/taxa_detected.tsv
resources/compare_otus.sh             # all five validated barcodes, 95 files
du -sh results; df -h .
```

Report: start and end, failed jobs if any, the comparison (all 95 files
should be `same`), the final table's size, and the disk used. Leave
everything in place: the project lead decides what to copy elsewhere and
what to clean up.

## Background

`README.md` describes the pipeline; `docs/data_catalogue.md` the samples,
the reference database and the sample sheet's columns; the
`docs/*_diagnostics.md` files the validation behind each step.
