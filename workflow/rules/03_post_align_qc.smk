# Stage 03 — Post-alignment QC: dedup, strandedness, gene-body coverage,
# library complexity, RNA-specific metrics. All outputs feed MultiQC.

import csv


def _picard_strand_flag(wildcards):
    """Return Picard CollectRnaSeqMetrics STRAND value from RSeQC inference.

    RSeQC labels are mapped to the Picard enum used by CollectRnaSeqMetrics.
    The common dUTP/TruSeq stranded case is featureCounts -s 2 and Picard
    SECOND_READ_TRANSCRIPTION_STRAND.
    """
    mapping = {
        "unstranded": "NONE",
        "forward": "FIRST_READ_TRANSCRIPTION_STRAND",
        "reverse": "SECOND_READ_TRANSCRIPTION_STRAND",
    }
    override = config.get("strandedness", "auto")
    if override != "auto":
        return mapping[override]
    path = RESULTS / "qc/strandedness.tsv"
    if not path.exists():
        return "NONE"
    with open(path) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if row["sample_id"] == wildcards.sample:
                return mapping.get(row["strandedness"], "NONE")
    return "NONE"


rule picard_mark_duplicates:
    input:  bam = RESULTS / "bam/{sample}.Aligned.sortedByCoord.out.bam"
    output:
        bam = RESULTS / "bam/{sample}.markdup.bam",
        metrics = RESULTS / "qc/picard/{sample}.markdup.metrics.txt"
    threads: config["threads"]["picard"]
    conda: "../envs/picard.yaml"
    log: RESULTS / "logs/picard_markdup/{sample}.log"
    shell:
        r"""
        picard MarkDuplicates \
            I={input.bam} O={output.bam} M={output.metrics} \
            REMOVE_DUPLICATES=false \
            VALIDATION_STRINGENCY=LENIENT 2> {log}
        samtools index -@ {threads} {output.bam}
        """

rule rseqc_infer_experiment:
    """Auto-detect strandedness. Output parsed by `infer_strandedness.py`."""
    input:
        bam = RESULTS / "bam/{sample}.Aligned.sortedByCoord.out.bam",
        bed = REF["bed12"]
    output: RESULTS / "qc/rseqc/{sample}.infer_experiment.txt"
    conda: "../envs/rseqc.yaml"
    log: RESULTS / "logs/rseqc_infer/{sample}.log"
    shell:
        r"""
        infer_experiment.py -i {input.bam} -r {input.bed} > {output} 2> {log}
        """

rule strandedness_summary:
    """Aggregate per-sample strandedness calls into one TSV consumed by featureCounts/Salmon/Picard."""
    input:
        per_sample = expand(RESULTS / "qc/rseqc/{sample}.infer_experiment.txt", sample=SAMPLE_IDS)
    output:
        tsv = RESULTS / "qc/strandedness.tsv"
    params:
        override = config["strandedness"]
    conda: "../envs/pandas.yaml"
    log: RESULTS / "logs/strandedness/summary.log"
    script: "../scripts/infer_strandedness.py"

rule rseqc_gene_body:
    input:
        bam = RESULTS / "bam/{sample}.markdup.bam",
        bed = REF.get("rseqc_housekeeping_bed", REF["bed12"])
    output:
        txt = RESULTS / "qc/rseqc/{sample}.geneBodyCoverage.txt",
        pdf = RESULTS / "qc/rseqc/{sample}.geneBodyCoverage.curves.pdf"
    params:
        prefix = lambda wc: str(RESULTS / f"qc/rseqc/{wc.sample}")
    conda: "../envs/rseqc.yaml"
    log: RESULTS / "logs/rseqc_gbc/{sample}.log"
    shell:
        r"""
        geneBody_coverage.py -i {input.bam} -r {input.bed} -o {params.prefix} 2> {log}
        """

rule rseqc_read_distribution:
    input:
        bam = RESULTS / "bam/{sample}.markdup.bam",
        bed = REF["bed12"]
    output: RESULTS / "qc/rseqc/{sample}.read_distribution.txt"
    conda: "../envs/rseqc.yaml"
    log: RESULTS / "logs/rseqc_rd/{sample}.log"
    shell: "read_distribution.py -i {input.bam} -r {input.bed} > {output} 2> {log}"

rule make_refflat:
    """Build a Picard-compatible refFlat from the species GTF (one-shot per run)."""
    input:
        gtf = REF["gtf"]
    output:
        refflat = REF.get("refflat", str(RESULTS / "refs" / "refFlat.txt"))
    conda: "../envs/ucsc.yaml"
    log: RESULTS / "logs/make_refflat/refflat.log"
    shell:
        r"""
        mkdir -p $(dirname {output.refflat})
        tmpgp=$(mktemp /tmp/refflat_XXXXXX.gp)
        gtfToGenePred -genePredExt {input.gtf} "$tmpgp" 2> {log}
        awk 'BEGIN{{OFS="\t"}} {{print $12,$1,$2,$3,$4,$5,$6,$7,$8,$9,$10}}' \
            "$tmpgp" > {output.refflat} 2>> {log}
        rm -f "$tmpgp"
        """

rule picard_rnaseq_metrics:
    input:
        bam = RESULTS / "bam/{sample}.markdup.bam",
        refflat = REF.get("refflat", str(RESULTS / "refs" / "refFlat.txt")),
        strand_summary = RESULTS / "qc/strandedness.tsv"
    output: RESULTS / "qc/picard/{sample}.rnaseq_metrics.txt"
    params:
        strand = _picard_strand_flag
    threads: config["threads"]["picard"]
    conda: "../envs/picard.yaml"
    log: RESULTS / "logs/picard_rnaseq/{sample}.log"
    shell:
        r"""
        picard CollectRnaSeqMetrics \
            I={input.bam} O={output} \
            REF_FLAT={input.refflat} \
            STRAND={params.strand} \
            VALIDATION_STRINGENCY=LENIENT 2> {log}
        """

rule qualimap_rnaseq:
    input:
        bam = RESULTS / "bam/{sample}.markdup.bam",
        gtf = REF["gtf"]
    output: RESULTS / "qc/qualimap/{sample}/qualimapReport.html"
    params: outdir = lambda wc: str(RESULTS / f"qc/qualimap/{wc.sample}")
    threads: config["threads"]["qualimap"]
    conda: "../envs/qualimap.yaml"
    log: RESULTS / "logs/qualimap/{sample}.log"
    shell:
        r"""
        qualimap rnaseq -bam {input.bam} -gtf {input.gtf} \
            -outdir {params.outdir} -outfile {wildcards.sample} \
            -pe --java-mem-size=8G 2> {log}
        """

rule samtools_flagstat:
    input:  bam = RESULTS / "bam/{sample}.Aligned.sortedByCoord.out.bam"
    output: RESULTS / "qc/flagstat/{sample}.flagstat.txt"
    threads: config["threads"]["samtools"]
    conda: "../envs/samtools.yaml"
    shell: "samtools flagstat -@ {threads} {input.bam} > {output}"

rule bam_coverage:
    """Per-sample normalised bigWig via deepTools bamCoverage (BPM, bin=10 bp)."""
    input:
        bam = RESULTS / "bam/{sample}.markdup.bam"
    output:
        bw = RESULTS / "tracks/{sample}.bw"
    params:
        binsize   = 10,
        normalize = "BPM"
    threads: 8
    conda: "../envs/deeptools.yaml"
    log: RESULTS / "logs/bam_coverage/{sample}.log"
    shell:
        r"""
        bamCoverage --bam {input.bam} -o {output.bw} \
            --binSize {params.binsize} \
            --normalizeUsing {params.normalize} \
            --numberOfProcessors {threads} \
            --skipNonCoveredRegions \
            2> {log}
        """

rule preseq_complexity:
    """Library-complexity curve. Saturated curves = adequate sequencing depth."""
    input:
        bam = RESULTS / "bam/{sample}.Aligned.sortedByCoord.out.bam"
    output:
        lc = RESULTS / "qc/preseq/{sample}.lc_extrap.txt"
    conda: "../envs/preseq.yaml"
    log: RESULTS / "logs/preseq/{sample}.log"
    shell:
        r"""
        preseq lc_extrap -B {input.bam} -o {output.lc} 2> {log} || \
            echo "preseq lc_extrap failed (likely too few reads)" > {output.lc}
        """
