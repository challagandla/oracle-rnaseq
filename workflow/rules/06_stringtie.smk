# Stage 06 — Novel transcript assembly with StringTie 2.
# Per-sample assembly → StringTie --merge → gffcompare vs reference annotation.

rule stringtie_per_sample:
    input:
        bam = RESULTS / "bam/{sample}.markdup.bam",
        gtf = REF["gtf"],
        strand_summary = RESULTS / "qc/strandedness.tsv"
    output:
        gtf = RESULTS / "stringtie/{sample}/transcripts.gtf"
    params:
        min_iso = config["stringtie"]["min_isoform_abundance"],
        min_len = config["stringtie"]["min_transcript_length"],
        min_anchor = config["stringtie"]["min_anchor_length"],
        min_junc_cov = config["stringtie"]["min_junction_coverage"],
        conservative = "-c" if config["stringtie"]["conservative"] else ""
    threads: config["threads"]["stringtie"]
    conda: "../envs/stringtie.yaml"
    log: RESULTS / "logs/stringtie/{sample}.log"
    shell:
        r"""
        strand_label=$(awk -F '\t' -v sample="{wildcards.sample}" \
            '$1 == sample {{print $2; exit}}' {input.strand_summary:q})
        case "$strand_label" in
            forward) strand="--fr" ;;
            reverse) strand="--rf" ;;
            unstranded) strand="" ;;
            *) echo "ERROR: missing or invalid StringTie strand call for {wildcards.sample}: $strand_label" >&2; exit 1 ;;
        esac
        stringtie {input.bam:q} -G {input.gtf:q} -o {output.gtf:q} \
            -p {threads} \
            -f {params.min_iso} -m {params.min_len} \
            -a {params.min_anchor} -j {params.min_junc_cov} \
            {params.conservative} $strand 2> {log:q}
        """

rule stringtie_merge:
    """Merge per-sample assemblies into a single unified annotation."""
    input:
        gtfs = expand(RESULTS / "stringtie/{sample}/transcripts.gtf", sample=SAMPLE_IDS),
        ref_gtf = REF["gtf"]
    output:
        gtf = RESULTS / "stringtie/merged.gtf",
        gtf_list = RESULTS / "stringtie/assembly_gtfs.txt"
    threads: config["threads"]["stringtie"]
    conda: "../envs/stringtie.yaml"
    log: RESULTS / "logs/stringtie/merge.log"
    shell:
        r"""
        printf '%s\n' {input.gtfs:q} > {output.gtf_list:q}
        stringtie --merge -G {input.ref_gtf:q} -o {output.gtf:q} \
            -p {threads} {output.gtf_list:q} 2> {log:q}
        """

rule gffcompare:
    """Flag novel vs known transcripts in the merged assembly."""
    input:
        merged = RESULTS / "stringtie/merged.gtf",
        ref    = REF["gtf"]
    output:
        stats = RESULTS / "stringtie/gffcompare.stats",
        tracking = RESULTS / "stringtie/gffcompare.tracking",
        annot = RESULTS / "stringtie/gffcompare.annotated.gtf"
    params:
        prefix = lambda wc: str(RESULTS / "stringtie/gffcompare")
    conda: "../envs/stringtie.yaml"
    log: RESULTS / "logs/gffcompare/gffcompare.log"
    shell:
        r"""
        gffcompare -r {input.ref:q} -o {params.prefix:q} {input.merged:q} 2> {log:q}
        """
