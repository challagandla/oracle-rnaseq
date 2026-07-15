# Stage 05 — Transcript-level quantification (Salmon).
# Independent of featureCounts; both can run. Use Salmon for isoform DE / tximport.

rule salmon_quant:
    input:
        r1  = RESULTS / "trimmed/{sample}_R1.trim.fastq.gz",
        r2  = RESULTS / "trimmed/{sample}_R2.trim.fastq.gz",
        idx = REF["salmon_index"]
    output:
        quant = RESULTS / "salmon/{sample}/quant.sf",
        meta  = RESULTS / "salmon/{sample}/meta_info.json"
    params:
        outdir = lambda wc: str(RESULTS / f"salmon/{wc.sample}"),
        libtype = config["salmon"]["libtype"],
        nboot = config["salmon"]["num_bootstraps"],
        gc = "--gcBias" if config["salmon"]["gc_bias"] else "",
        sb = "--seqBias" if config["salmon"]["seq_bias"] else ""
    threads: config["threads"]["salmon"]
    conda: "../envs/salmon.yaml"
    log: RESULTS / "logs/salmon/{sample}.log"
    shell:
        r"""
        salmon quant -i {input.idx:q} -l {params.libtype:q} \
            -1 {input.r1:q} -2 {input.r2:q} \
            -p {threads} \
            --numBootstraps {params.nboot} \
            --validateMappings {params.gc} {params.sb} \
            -o {params.outdir:q} 2> {log:q}
        # Salmon writes meta_info.json under aux_info/. Fail loudly if absent —
        # a missing meta file means the quant did not complete correctly.
        cp {params.outdir:q}/aux_info/meta_info.json {output.meta:q} 2>> {log:q}
        """
