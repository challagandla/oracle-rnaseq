"""Installer-only DAG: create and smoke-test every unique rule environment.

These no-input rules let a first-time installation finish before reference and
FASTQ downloads. The production workflow remains workflow/Snakefile.
"""


rule all:
    input:
        ".snakemake/deployment/rna_coreutils.ok",
        ".snakemake/deployment/rna_deeptools.ok",
        ".snakemake/deployment/rna_deseq2.ok",
        ".snakemake/deployment/rna_fastq_screen.ok",
        ".snakemake/deployment/rna_multiqc.ok",
        ".snakemake/deployment/rna_pandas.ok",
        ".snakemake/deployment/rna_picard.ok",
        ".snakemake/deployment/rna_preseq.ok",
        ".snakemake/deployment/rna_qc.ok",
        ".snakemake/deployment/rna_qualimap.ok",
        ".snakemake/deployment/rna_rseqc.ok",
        ".snakemake/deployment/rna_salmon.ok",
        ".snakemake/deployment/rna_samtools.ok",
        ".snakemake/deployment/rna_star.ok",
        ".snakemake/deployment/rna_stringtie.ok",
        ".snakemake/deployment/rna_subread.ok",
        ".snakemake/deployment/rna_ucsc.ok",


rule check_coreutils_environment:
    output: touch(".snakemake/deployment/rna_coreutils.ok")
    conda: "envs/coreutils.yaml"
    shell:
        """
        cp --version
        grep --version
        gunzip --version
        mkdir -p .snakemake/deployment
        touch {output}
        """


rule check_deeptools_environment:
    output: touch(".snakemake/deployment/rna_deeptools.ok")
    conda: "envs/deeptools.yaml"
    shell:
        """
        bamCoverage --version
        mkdir -p .snakemake/deployment
        touch {output}
        """


rule check_deseq2_environment:
    output: touch(".snakemake/deployment/rna_deseq2.ok")
    conda: "envs/deseq2.yaml"
    shell:
        r"""
        Rscript -e 'invisible(lapply(c("DESeq2", "tximport", "apeglm", "clusterProfiler", "fgsea", "sva", "ComplexHeatmap"), library, character.only=TRUE)); cat("RNA analysis imports OK\n")'
        mkdir -p .snakemake/deployment
        touch {output}
        """


rule check_fastq_screen_environment:
    output: touch(".snakemake/deployment/rna_fastq_screen.ok")
    conda: "envs/fastq_screen.yaml"
    shell:
        """
        command -v fastq_screen >/dev/null
        bowtie2 --version
        wget --version
        mkdir -p .snakemake/deployment
        touch {output}
        """


rule check_multiqc_environment:
    output: touch(".snakemake/deployment/rna_multiqc.ok")
    conda: "envs/multiqc.yaml"
    shell:
        """
        multiqc --version
        mkdir -p .snakemake/deployment
        touch {output}
        """


rule check_pandas_environment:
    output: touch(".snakemake/deployment/rna_pandas.ok")
    conda: "envs/pandas.yaml"
    shell:
        r"""
        python -c 'import pandas, yaml; print("pandas + PyYAML imports OK")'
        mkdir -p .snakemake/deployment
        touch {output}
        """


rule check_picard_environment:
    output: touch(".snakemake/deployment/rna_picard.ok")
    conda: "envs/picard.yaml"
    shell:
        """
        command -v picard >/dev/null
        samtools --version
        mkdir -p .snakemake/deployment
        touch {output}
        """


rule check_preseq_environment:
    output: touch(".snakemake/deployment/rna_preseq.ok")
    conda: "envs/preseq.yaml"
    shell:
        """
        command -v preseq >/dev/null
        mkdir -p .snakemake/deployment
        touch {output}
        """


rule check_qc_environment:
    output: touch(".snakemake/deployment/rna_qc.ok")
    conda: "envs/qc.yaml"
    shell:
        """
        fastqc --version
        fastp --version
        mkdir -p .snakemake/deployment
        touch {output}
        """


rule check_qualimap_environment:
    output: touch(".snakemake/deployment/rna_qualimap.ok")
    conda: "envs/qualimap.yaml"
    shell:
        """
        command -v qualimap >/dev/null
        mkdir -p .snakemake/deployment
        touch {output}
        """


rule check_rseqc_environment:
    output: touch(".snakemake/deployment/rna_rseqc.ok")
    conda: "envs/rseqc.yaml"
    shell:
        """
        command -v infer_experiment.py >/dev/null
        command -v geneBody_coverage.py >/dev/null
        command -v read_distribution.py >/dev/null
        mkdir -p .snakemake/deployment
        touch {output}
        """


rule check_salmon_environment:
    output: touch(".snakemake/deployment/rna_salmon.ok")
    conda: "envs/salmon.yaml"
    shell:
        """
        salmon --version
        mkdir -p .snakemake/deployment
        touch {output}
        """


rule check_samtools_environment:
    output: touch(".snakemake/deployment/rna_samtools.ok")
    conda: "envs/samtools.yaml"
    shell:
        """
        samtools --version
        mkdir -p .snakemake/deployment
        touch {output}
        """


rule check_star_environment:
    output: touch(".snakemake/deployment/rna_star.ok")
    conda: "envs/star.yaml"
    shell:
        """
        STAR --version
        samtools --version
        mkdir -p .snakemake/deployment
        touch {output}
        """


rule check_stringtie_environment:
    output: touch(".snakemake/deployment/rna_stringtie.ok")
    conda: "envs/stringtie.yaml"
    shell:
        """
        stringtie --version
        command -v gffcompare >/dev/null
        mkdir -p .snakemake/deployment
        touch {output}
        """


rule check_subread_environment:
    output: touch(".snakemake/deployment/rna_subread.ok")
    conda: "envs/subread.yaml"
    shell:
        """
        featureCounts -v
        mkdir -p .snakemake/deployment
        touch {output}
        """


rule check_ucsc_environment:
    output: touch(".snakemake/deployment/rna_ucsc.ok")
    conda: "envs/ucsc.yaml"
    shell:
        """
        command -v gtfToGenePred >/dev/null
        command -v genePredToBed >/dev/null
        command -v liftOver >/dev/null
        mkdir -p .snakemake/deployment
        touch {output}
        """
