# Phase 2.1 — per-amplicon demultiplexing with cutadapt.
#
# Goes at workflow/rules/demux.smk (replaces the stub). Starter to iterate on —
# prototype the cutadapt command standalone on one barcode first, then run
# through Snakemake. Validate against the mock community in Phase 4.
#
# KEY IDEA: bin each read by the PRIMER PAIR (linked adapter, both ends), not a
# single primer, because primers are shared across pairs (LCO with HCO/CFMRa/
# mlCOIintR; CFMRa and mlCOIintR each shared). Reads are unoriented, so use
# --revcomp. Reads are Nanopore-barcode-trimmed but PCR-primer-intact.
#
# KNOWN RISK — internal priming sites: shorter-amplicon reverse primers
# (mlCOIintR, CFMRa) bind INTERNALLY within the 709 bp Folmer amplicon, so a
# long read can spuriously match a short-amplicon adapter and be mis-binned +
# mis-trimmed. The per-amplicon length gate (rule length_gate below, using
# config amplicons min/max) is the guard. Verify per-bin length distributions.

# --- primers, loaded from config["primers"] (config/primers.fasta) ---------
def _load_primers(fasta_path):
    primers = {}
    name, seq = None, []
    with open(fasta_path) as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith(";"):
                continue
            if line.startswith(">"):
                if name:
                    primers[name] = "".join(seq)
                name, seq = line[1:].split()[0], []
            else:
                seq.append(line)
        if name:
            primers[name] = "".join(seq)
    return primers

PRIMERS = _load_primers(config["primers"])

# amplicon name -> (forward primer, reverse primer). Names MUST match the keys
# in config["amplicons"] so the length gate can look up each window.
AMPLICON_PAIRS = {
    "LCO_HCO":       ("LCO1490",   "HCO2198"),
    "LCO_CFMRa":     ("LCO1490",   "CO1CFMRa"),
    "ZBJ_CFMRa":     ("ZBJArtF1c", "CO1CFMRa"),
    "HymCOI_LepR1":  ("HymCOIF",   "LepR1"),
    "ZBJ_mlCOIintR": ("ZBJArtF1c", "mlCOIintR"),
    "LCO_mlCOIintR": ("LCO1490",   "mlCOIintR"),
    "LepiLuc":       ("LepiLucF",  "LepiLucR"),
    "Ins_16S":       ("InsF",      "InsR"),
}

# IUPAC-aware reverse complement (primers contain degenerate bases).
_IUPAC_COMP = str.maketrans("ACGTRYSWKMBDHVN", "TGCAYRSWMKVHDBN")
def _revcomp(seq):
    return seq.translate(_IUPAC_COMP)[::-1]

# Build cutadapt linked-adapter args: read = FWD ... revcomp(REV).
# --discard-untrimmed keeps only reads matching a full pair; {name} demuxes.
def _linked_adapters():
    args = []
    for name, (f, r) in AMPLICON_PAIRS.items():
        args.append(f'-g "{name}={PRIMERS[f]}...{_revcomp(PRIMERS[r])}"')
    return " ".join(args)


rule check_basecall_model:
    """Verify a barcode's actual basecall model matches config["basecalling"]["model"].
    Gates the whole per-barcode pipeline as early as possible -- barcode_71's
    own reads disagreed with LMU's verbal SUP claim (see
    docs/demux_diagnostics.md); other barcodes could plausibly have been
    basecalled differently. Fails loudly on mismatch rather than silently
    assuming the config default holds for every barcode."""
    input:
        reads="resources/reads/{barcode}.fastq.gz",
        script="workflow/scripts/check_basecall_model.py",
    output:
        "results/logs/basecall_check/{barcode}.ok",
    params:
        expected=config["basecalling"]["model"],
    shell:
        r"""
        python workflow/scripts/check_basecall_model.py \
            --fastq {input.reads} \
            --expected-model "{params.expected}" \
            --out {output}
        """


rule demux_by_primer:
    """Split one barcode's reads into per-amplicon bins by primer pair."""
    input:
        reads="resources/reads/{barcode}.fastq.gz",
        primers=config["primers"],
        basecall_check="results/logs/basecall_check/{barcode}.ok",
    output:
        # {{name}} is expanded by cutadapt at runtime, not by Snakemake.
        # 'unknown' catches reads matching no pair (kept for QC, then dropped
        # downstream — NOT --discard-untrimmed, which would prevent cutadapt
        # from ever writing to the 'unknown' file at all).
        expand("results/demux/{{barcode}}/{amplicon}.fastq.gz",
               amplicon=list(AMPLICON_PAIRS) + ["unknown"]),
    params:
        adapters=_linked_adapters(),
        error=config.get("demux", {}).get("error_rate", 0.15),  # tune in Phase 4
        outdir=lambda wc: f"results/demux/{wc.barcode}",
        names=" ".join(AMPLICON_PAIRS),
    log:
        "results/logs/demux/{barcode}.log",
    conda:
        "../envs/cutadapt.yaml"
    threads: 4
    shell:
        r"""
        mkdir -p {params.outdir}
        cutadapt \
            --revcomp \
            -e {params.error} \
            -j {threads} \
            {params.adapters} \
            -o "{params.outdir}/{{name}}.fastq.gz" \
            {input.reads} > {log} 2>&1
        # cutadapt writes one file per adapter name + 'unknown'; ensure any
        # bin with zero reads still exists so downstream rules don't break.
        for a in {params.names} unknown; do
            f="{params.outdir}/$a.fastq.gz"
            [ -e "$f" ] || : | gzip > "$f"
        done
        """


rule length_gate:
    """Drop reads outside the amplicon's expected length window.
    Immediate guard against internal-priming mis-binning. Windows come from
    config['amplicons'][<amplicon>] = {min, max}."""
    input:
        "results/demux/{barcode}/{amplicon}.fastq.gz",
    output:
        "results/demux_gated/{barcode}/{amplicon}.fastq.gz",
    params:
        lo=lambda wc: config["amplicons"][wc.amplicon]["min"],
        hi=lambda wc: config["amplicons"][wc.amplicon]["max"],
    log:
        "results/logs/length_gate/{barcode}_{amplicon}.log",
    conda:
        "../envs/cutadapt.yaml"
    shell:
        r"""
        cutadapt -m {params.lo} -M {params.hi} \
            -o {output} {input} > {log} 2>&1
        """


# --- QC helper: per-bin read counts + length summary (run manually) ----------
# seqkit stats -a results/demux_gated/<barcode>/*.fastq.gz
# Check: 'unknown' fraction is low; each bin's mean length ~ its target
# amplicon size; no bin is unexpectedly empty. If 'unknown' is high, relax
# --error; if bins bleed into each other, tighten it or the length windows.
