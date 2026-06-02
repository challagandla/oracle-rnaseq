# Stage 09 — Hand off to the R DESeq2 pipeline.
# The R script reads the design formula, comparisons, batch column from config.yaml.

rule run_deseq2:
    input:
        counts = RESULTS / "r_inputs/counts.tsv",
        meta   = RESULTS / "r_inputs/metadata.tsv",
        tx2gene = RESULTS / "r_inputs/tx2gene.tsv",
        cfg    = "config/config.yaml"
    output:
        done = RESULTS / "r_outputs/.done",
        summary = RESULTS / "r_outputs/analysis_summary.csv",
        sessioninfo = RESULTS / "r_outputs/sessionInfo.txt"
    params:
        out_dir = RESULTS / "r_outputs",
        rscript = "R/deseq2_pipeline.R"
    conda: "../envs/deseq2.yaml"
    log: RESULTS / "logs/run_deseq2/deseq2.log"
    shell:
        r"""
        mkdir -p {params.out_dir}
        Rscript {params.rscript} \
            --counts {input.counts} \
            --metadata {input.meta} \
            --tx2gene {input.tx2gene} \
            --config  {input.cfg} \
            --outdir  {params.out_dir} 2> {log}
        touch {output.done}
        """
