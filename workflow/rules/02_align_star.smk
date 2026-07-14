# Stage 02 — STAR splice-aware alignment (two-pass for novel-junction discovery)
rule star_align:
    input:
        r1 = RESULTS / "trimmed/{sample}_R1.trim.fastq.gz",
        r2 = RESULTS / "trimmed/{sample}_R2.trim.fastq.gz",
        idx = REF["star_index"],
        gtf = REF["gtf"]
    output:
        bam = RESULTS / "bam/{sample}.Aligned.sortedByCoord.out.bam",
        bai = RESULTS / "bam/{sample}.Aligned.sortedByCoord.out.bam.bai",
        sj  = RESULTS / "bam/{sample}.SJ.out.tab",
        log_final = RESULTS / "bam/{sample}.Log.final.out",
        chim = RESULTS / "bam/{sample}.Chimeric.out.junction"
    params:
        prefix = lambda wc: str(RESULTS / f"bam/{wc.sample}."),
        twopass = config["star"]["twopass_mode"],
        cfg = config["star"]
    threads: config["threads"]["star"]
    resources:
        mem_mb = int(config["star"]["limitBAMsortRAM"] / 1_000_000) + 4000
    conda: "../envs/star.yaml"
    log: RESULTS / "logs/star/{sample}.log"
    shell:
        r"""
        STAR \
            --runThreadN {threads} \
            --genomeDir {input.idx:q} \
            --readFilesIn {input.r1:q} {input.r2:q} \
            --readFilesCommand zcat \
            --twopassMode {params.twopass} \
            --sjdbGTFfile {input.gtf:q} \
            --outFileNamePrefix {params.prefix:q} \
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
            2> {log:q}
        samtools index -@ {threads} -o {output.bai:q} {output.bam:q}
        # touch any expected outputs the run may not have produced
        [ -e {output.chim:q} ] || touch {output.chim:q}
        """
