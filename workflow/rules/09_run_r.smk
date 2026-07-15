# Stage 09 — Hand off to the R DESeq2 pipeline.
# The R script reads the design formula, comparisons, batch column from config.yaml.

rule run_deseq2:
    input:
        counts = RESULTS / "r_inputs/counts.tsv",
        meta   = RESULTS / "r_inputs/metadata.tsv",
        tx2gene = RESULTS / "r_inputs/tx2gene.tsv",
        cfg    = RESULTS / "r_inputs/resolved_config.yaml",
        species_cfg = config["species_yaml"],
        salmon = salmon_quant_inputs()
    output:
        done = RESULTS / "r_outputs/.done",
        summary = RESULTS / "r_outputs/analysis_summary.csv",
        sessioninfo = RESULTS / "r_outputs/sessionInfo.txt",
        design = RESULTS / "r_outputs/design_matrix.tsv",
        metadata_used = RESULTS / "r_outputs/metadata_used.tsv",
        result_names = RESULTS / "r_outputs/results_names.txt",
        count_source = RESULTS / "r_outputs/count_source.txt"
    params:
        out_dir = RESULTS / "r_outputs",
        rscript = "R/deseq2_pipeline.R"
    conda: "../envs/deseq2.yaml"
    log: RESULTS / "logs/run_deseq2/deseq2.log"
    shell:
        r"""
        mkdir -p {params.out_dir:q}
        Rscript {params.rscript:q} \
            --counts {input.counts:q} \
            --metadata {input.meta:q} \
            --tx2gene {input.tx2gene:q} \
            --config  {input.cfg:q} \
            --species-config {input.species_cfg:q} \
            --outdir  {params.out_dir:q} > {log:q} 2>&1
        touch {output.done:q}
        """
