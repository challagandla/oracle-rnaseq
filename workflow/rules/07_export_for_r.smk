# Stage 07 — Bundle outputs for the R DESeq2 script.
# Produces counts.tsv (samples x genes), tx2gene.tsv, metadata.tsv.

rule merge_counts:
    """Combine per-sample featureCounts into a single genes-by-samples matrix."""
    input:
        per_sample = expand(RESULTS / "counts/{sample}.featureCounts.txt", sample=SAMPLE_IDS)
    output:
        counts = RESULTS / "r_inputs/counts.tsv"
    conda: "../envs/pandas.yaml"
    log: RESULTS / "logs/merge_counts/merge.log"
    script: "../scripts/make_counts_for_r.py"

rule emit_metadata:
    """Materialise samples.tsv into r_inputs/metadata.tsv with sample_id as row 1."""
    input:
        sheet = config["samples_tsv"]
    output:
        meta = RESULTS / "r_inputs/metadata.tsv"
    conda: "../envs/coreutils.yaml"
    log: RESULTS / "logs/emit_metadata/emit.log"
    shell:
        r"""
        # Drop comment lines, then write tab-separated metadata.
        grep -v '^#' {input.sheet} > {output.meta} 2> {log}
        """

rule emit_tx2gene:
    """Stage the species tx2gene mapping for tximport."""
    input:
        tx2gene = REF["tx2gene"]
    output:
        tx2gene = RESULTS / "r_inputs/tx2gene.tsv"
    conda: "../envs/coreutils.yaml"
    shell: "cp {input.tx2gene} {output.tx2gene}"

# NB: export_for_r convenience rule is declared in the main Snakefile.
