# Stage 08 — Aggregate every QC tool's output into one HTML report.

rule multiqc_report:
    input:
        # Listing key inputs forces MultiQC to wait for them; it then scans the dir.
        fastqc  = expand(RESULTS / "qc/fastqc_raw/{sample}_R1_fastqc.html", sample=SAMPLE_IDS),
        fastp   = expand(RESULTS / "qc/fastp/{sample}.fastp.json", sample=SAMPLE_IDS),
        star    = expand(RESULTS / "bam/{sample}.Log.final.out", sample=SAMPLE_IDS),
        flagst  = expand(RESULTS / "qc/flagstat/{sample}.flagstat.txt", sample=SAMPLE_IDS),
        markdup = expand(RESULTS / "qc/picard/{sample}.markdup.metrics.txt", sample=SAMPLE_IDS),
        rseqc   = expand(RESULTS / "qc/rseqc/{sample}.infer_experiment.txt", sample=SAMPLE_IDS),
        qualim  = expand(RESULTS / "qc/qualimap/{sample}/qualimapReport.html", sample=SAMPLE_IDS),
        fcounts = expand(RESULTS / "counts/{sample}.featureCounts.txt.summary", sample=SAMPLE_IDS),
        salmon  = expand(RESULTS / "salmon/{sample}/meta_info.json", sample=SAMPLE_IDS),
        picard_rna = expand(RESULTS / "qc/picard/{sample}.rnaseq_metrics.txt", sample=SAMPLE_IDS),
        preseq  = expand(RESULTS / "qc/preseq/{sample}.lc_extrap.txt", sample=SAMPLE_IDS),
        gbc     = expand(RESULTS / "qc/rseqc/{sample}.geneBodyCoverage.txt", sample=SAMPLE_IDS),
        rdist   = expand(RESULTS / "qc/rseqc/{sample}.read_distribution.txt", sample=SAMPLE_IDS),
        # Cross-contamination tables — empty list when fastq_screen is disabled.
        fqscreen = contamination_outputs()
    output:
        html = RESULTS / "multiqc/multiqc_report.html"
    params:
        outdir = RESULTS / "multiqc",
        scan = RESULTS
    conda: "../envs/multiqc.yaml"
    log: RESULTS / "logs/multiqc/multiqc.log"
    shell:
        r"""
        multiqc -f -o {params.outdir:q} -n multiqc_report {params.scan:q} 2> {log:q}
        """
