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
        grep -v '^#' {input.sheet:q} > {output.meta:q} 2> {log:q}
        """

rule emit_tx2gene:
    """Stage the species tx2gene mapping for tximport."""
    input:
        tx2gene = REF["tx2gene"]
    output:
        tx2gene = RESULTS / "r_inputs/tx2gene.tsv"
    conda: "../envs/coreutils.yaml"
    log: RESULTS / "logs/emit_tx2gene/emit.log"
    shell: "cp {input.tx2gene:q} {output.tx2gene:q} 2> {log:q}"


rule emit_resolved_config:
    """Persist the fully merged config, including CLI config/overrides."""
    input:
        sources = CONFIG_SOURCES
    output:
        config = RESULTS / "r_inputs/resolved_config.yaml"
    params:
        digest = CONFIG_DIGEST
    conda: "../envs/pandas.yaml"
    log: RESULTS / "logs/emit_resolved_config/emit.log"
    script: "../scripts/write_resolved_config.py"

# NB: export_for_r convenience rule is declared in the main Snakefile.
