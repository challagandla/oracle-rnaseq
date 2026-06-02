# Stage 04 — Gene-level read counts with featureCounts (Subread).
# Strandedness pulled from the per-sample inference in stage 03 unless overridden.

def _strand_flag(wildcards):
    """Return featureCounts -s value: 0 unstranded, 1 forward, 2 reverse."""
    import csv
    mapping = {"unstranded": 0, "forward": 1, "reverse": 2}
    override = config.get("strandedness", "auto")
    if override != "auto":
        return mapping[override]
    # parse the summary TSV produced in stage 03
    path = RESULTS / "qc/strandedness.tsv"
    if not path.exists():
        return 0   # safe default; rerun stage 03 before this
    with open(path) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if row["sample_id"] == wildcards.sample:
                return mapping[row["strandedness"]]
    return 0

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
        strand      = _strand_flag,
        paired      = "-p --countReadPairs" if config["featurecounts"]["paired"] else "",
        primary     = "--primary" if config["featurecounts"]["primary_only"] else "",
        min_overlap = config["featurecounts"]["min_overlap"],
        frac_overlap = config["featurecounts"]["fraction_overlap"],
        chimeric    = "--countChimericFragments" if config["featurecounts"]["count_chimeric"] else ""
    threads: config["threads"]["featurecounts"]
    conda: "../envs/subread.yaml"
    log: RESULTS / "logs/featurecounts/{sample}.log"
    shell:
        r"""
        featureCounts -T {threads} \
            -a {input.gtf} \
            -F GTF -t {params.ft} -g {params.attr} \
            -s {params.strand} \
            --minOverlap {params.min_overlap} \
            --fracOverlap {params.frac_overlap} \
            {params.paired} {params.primary} {params.chimeric} \
            -o {output.counts} \
            {input.bam} 2> {log}
        """
