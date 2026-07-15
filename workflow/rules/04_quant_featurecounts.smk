# Stage 04 — Gene-level read counts with featureCounts (Subread).
# Strandedness pulled from the per-sample inference in stage 03 unless overridden.

rule featurecounts:
    input:
        bam = RESULTS / "bam/{sample}.markdup.bam",
        gtf = REF["gtf"],
        strand_summary = RESULTS / "qc/strandedness.tsv"
    output:
        counts = RESULTS / "counts/{sample}.featureCounts.txt",
        summary = RESULTS / "counts/{sample}.featureCounts.txt.summary"
    params:
        ft          = config["featurecounts"]["feature_type"],
        attr        = config["featurecounts"]["attribute"],
        paired      = "-p --countReadPairs" if config["featurecounts"]["paired"] else "",
        both_mapped = "-B" if config["featurecounts"].get("require_both_ends_mapped", True) else "",
        primary     = "--primary" if config["featurecounts"]["primary_only"] else "",
        min_overlap = config["featurecounts"]["min_overlap"],
        frac_overlap = config["featurecounts"]["fraction_overlap"],
        chimeric    = "" if config["featurecounts"]["count_chimeric"] else "-C"
    threads: config["threads"]["featurecounts"]
    conda: "../envs/subread.yaml"
    log: RESULTS / "logs/featurecounts/{sample}.log"
    shell:
        r"""
        strand=$(awk -F '\t' -v sample="{wildcards.sample}" \
            '$1 == sample {{print $7; exit}}' {input.strand_summary:q})
        [[ "$strand" =~ ^[012]$ ]] || {{ echo "ERROR: invalid strand flag for {wildcards.sample}: $strand" >&2; exit 1; }}

        featureCounts -T {threads} \
            -a {input.gtf:q} \
            -F GTF -t {params.ft:q} -g {params.attr:q} \
            -s "$strand" \
            --minOverlap {params.min_overlap} \
            --fracOverlap {params.frac_overlap} \
            {params.paired} {params.both_mapped} {params.primary} {params.chimeric} \
            -o {output.counts:q} \
            {input.bam:q} 2> {log:q}
        """
