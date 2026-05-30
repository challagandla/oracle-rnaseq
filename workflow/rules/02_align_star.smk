# Stage 02 — STAR splice-aware alignment (two-pass for novel-junction discovery)
rule star_align:
    input:
        r1 = RESULTS / "trimmed/{sample}_R1.trim.fastq.gz",
        r2 = RESULTS / "trimmed/{sample}_R2.trim.fastq.gz",
        idx = REF["star_index"],
        gtf = REF["gtf"]
    output:
        bam = RESULTS / "bam/{sample}.Aligned.sortedByCoord.out.bam",
        sj  = RESULTS / "bam/{sample}.SJ.out.tab",
        log_final = RESULTS / "bam/{sample}.Log.final.out",
        chim = RESULTS / "bam/{sample}.Chimeric.out.junction"
    params:
        prefix = lambda wc: str(RESULTS / f"bam/{wc.sample}."),
        twopass = config["star"]["twopass_mode"],
        cfg = config["star"]
    threads: config["threads"]["star"]
    log: RESULTS / "logs/star/{sample}.log"
    shell:
        r"""
        STAR \
            --runThreadN {threads} \
            --genomeDir {input.idx} \
            --readFilesIn {input.r1} {input.r2} \
            --readFilesCommand zcat \
            --twopassMode {params.twopass} \
            --sjdbGTFfile {input.gtf} \
            --outFileNamePrefix {params.prefix} \
            --outSAMtype BAM SortedByCoordinate \
            --outSAMstrandField intronMotif \
            --outSAMunmapped Within \
            --outFilterType BySJout \
            --outFilterMultimapNmax {params.cfg[outFilterMultimapNmax]} \
            --alignSJoverhangMin {params.cfg[alignSJoverhangMin]} \
            --alignSJDBoverhangMin {params.cfg[alignSJDBoverhangMin]} \
            --alignIntronMin {params.cfg[alignIntronMin]} \
            --alignIntronMax {params.cfg[alignIntronMax]} \
            --alignMatesGapMax {params.cfg[alignMatesGapMax]} \
            --chimSegmentMin {params.cfg[chimSegmentMin]} \
            --chimOutType WithinBAM SoftClip \
            --limitBAMsortRAM {params.cfg[limitBAMsortRAM]} \
            2> {log}
        samtools index -@ {threads} {output.bam}
        # touch any expected outputs the run may not have produced
        [ -e {output.chim} ] || touch {output.chim}
        """

rule bam_coverage:
    """Per-sample coverage bigWig via deepTools bamCoverage.
    Replaces the legacy awk+bedGraphToBigWig pipeline (race-condition-prone)."""
    input:
        bam = RESULTS / "bam/{sample}.markdup.bam"
    output:
        bw = RESULTS / "tracks/{sample}.bw"
    params:
        binsize = 10,
        normalize = "BPM"                       # Bins Per Million; comparable across samples
    threads: 8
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
