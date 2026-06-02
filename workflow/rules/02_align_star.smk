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
    conda: "../envs/star.yaml"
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
            --outSAMtype {params.cfg[outSAMtype]} \
            --outSAMstrandField {params.cfg[outSAMstrandField]} \
            --outSAMunmapped {params.cfg[outSAMunmapped]} \
            --outFilterType {params.cfg[outFilterType]} \
            --outFilterMultimapNmax {params.cfg[outFilterMultimapNmax]} \
            --alignSJoverhangMin {params.cfg[alignSJoverhangMin]} \
            --alignSJDBoverhangMin {params.cfg[alignSJDBoverhangMin]} \
            --alignIntronMin {params.cfg[alignIntronMin]} \
            --alignIntronMax {params.cfg[alignIntronMax]} \
            --alignMatesGapMax {params.cfg[alignMatesGapMax]} \
            --chimSegmentMin {params.cfg[chimSegmentMin]} \
            --chimOutType {params.cfg[chimOutType]} \
            --limitBAMsortRAM {params.cfg[limitBAMsortRAM]} \
            2> {log}
        samtools index -@ {threads} {output.bam}
        # touch any expected outputs the run may not have produced
        [ -e {output.chim} ] || touch {output.chim}
        """

