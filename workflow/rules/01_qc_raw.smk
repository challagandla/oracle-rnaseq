# Stage 01 — FastQC + fastp adapter/quality trim
rule fastqc_raw:
    input:
        r1 = fastq_r1,
        r2 = fastq_r2
    output:
        r1_html = RESULTS / "qc/fastqc_raw/{sample}_R1_fastqc.html",
        r2_html = RESULTS / "qc/fastqc_raw/{sample}_R2_fastqc.html"
    params:
        outdir = RESULTS / "qc/fastqc_raw"
    threads: config["threads"]["fastqc"]
    conda: "../envs/qc.yaml"
    log: RESULTS / "logs/fastqc_raw/{sample}.log"
    shell:
        r"""
        outdir={params.outdir:q}
        mkdir -p "$outdir"
        fastqc -t {threads} -o "$outdir" {input.r1:q} {input.r2:q} 2> {log:q}

        # Derive FastQC's output stem robustly (.fastq.gz / .fq.gz / .fastq).
        s1=$(basename {input.r1:q}); s1=${{s1%.fastq.gz}}; s1=${{s1%.fq.gz}}; s1=${{s1%.fastq}}
        s2=$(basename {input.r2:q}); s2=${{s2%.fastq.gz}}; s2=${{s2%.fq.gz}}; s2=${{s2%.fastq}}

        # Fail loudly if FastQC did not produce the expected HTML — never '|| true'
        test -f "$outdir/${{s1}}_fastqc.html" || \
            {{ echo "ERROR: FastQC output missing for R1 (stem=${{s1}})" >&2; exit 1; }}
        test -f "$outdir/${{s2}}_fastqc.html" || \
            {{ echo "ERROR: FastQC output missing for R2 (stem=${{s2}})" >&2; exit 1; }}

        mv "$outdir/${{s1}}_fastqc.html" {output.r1_html:q} 2>> {log:q}
        mv "$outdir/${{s2}}_fastqc.html" {output.r2_html:q} 2>> {log:q}
        """

rule fastp_trim:
    """Adapter + quality trim. fastp report (JSON) ingested by MultiQC."""
    input:
        r1 = fastq_r1,
        r2 = fastq_r2
    output:
        r1   = RESULTS / "trimmed/{sample}_R1.trim.fastq.gz",
        r2   = RESULTS / "trimmed/{sample}_R2.trim.fastq.gz",
        json = RESULTS / "qc/fastp/{sample}.fastp.json",
        html = RESULTS / "qc/fastp/{sample}.fastp.html"
    threads: config["threads"]["fastp"]
    params:
        q  = config["fastp"]["quality_cutoff"],
        l  = config["fastp"]["length_required"],
        a1 = config["fastp"]["adapter_sequence"],
        a2 = config["fastp"]["adapter_sequence_r2"]
    conda: "../envs/qc.yaml"
    log: RESULTS / "logs/fastp/{sample}.log"
    shell:
        r"""
        fastp -i {input.r1:q} -I {input.r2:q} \
              -o {output.r1:q} -O {output.r2:q} \
              --adapter_sequence {params.a1:q} --adapter_sequence_r2 {params.a2:q} \
              --qualified_quality_phred {params.q} --length_required {params.l} \
              --detect_adapter_for_pe \
              --json {output.json:q} --html {output.html:q} \
              --thread {threads} 2> {log:q}
        """
