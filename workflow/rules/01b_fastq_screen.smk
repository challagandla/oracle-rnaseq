# Stage 01b — Cross-contamination / cross-species screening (FastQ Screen)
#
# Aligns a random subset of each sample's raw reads against a panel of reference
# genomes (the target species + common contaminants: other species, rRNA,
# mitochondria, vectors, PhiX, adapters, ...). The per-library hit table flags
# cross-species contamination, sample swaps, and unexpected sequence sources
# *before* you trust the downstream counts. MultiQC ingests the *_screen.txt
# tables (stage 08).
#
# The genome panel is NOT shipped with the repo. Build it once with the helper
# target below (downloads Babraham's pre-indexed Bowtie2 panel + a ready
# fastq_screen.conf), or point config["fastq_screen"]["conf"] at your own:
#
#   snakemake -s workflow/Snakefile --use-conda --cores 8 fastq_screen_genomes

rule fastq_screen:
    """Screen a subset of raw reads (R1 + R2) against the contaminant panel."""
    input:
        r1 = fastq_r1,
        r2 = fastq_r2
    output:
        r1_txt  = RESULTS / "qc/fastq_screen/{sample}_R1_screen.txt",
        r2_txt  = RESULTS / "qc/fastq_screen/{sample}_R2_screen.txt",
        r1_html = RESULTS / "qc/fastq_screen/{sample}_R1_screen.html",
        r2_html = RESULTS / "qc/fastq_screen/{sample}_R2_screen.html"
    params:
        outdir  = RESULTS / "qc/fastq_screen",
        conf    = config["fastq_screen"]["conf"],
        subset  = config["fastq_screen"]["subset"],
        aligner = config["fastq_screen"]["aligner"]
    threads: config["threads"]["fastq_screen"]
    conda: "../envs/fastq_screen.yaml"
    log: RESULTS / "logs/fastq_screen/{sample}.log"
    shell:
        r"""
        mkdir -p {params.outdir}

        # Fail early, with an actionable message, if the panel is not set up.
        test -f "{params.conf}" || {{
            echo "ERROR: FastQ Screen config not found: {params.conf}" >&2
            echo "Build the reference panel once with:" >&2
            echo "    snakemake -s workflow/Snakefile --use-conda --cores 8 fastq_screen_genomes" >&2
            echo "or point config['fastq_screen']['conf'] at an existing fastq_screen.conf." >&2
            exit 1
        }}

        fastq_screen --aligner {params.aligner} --conf {params.conf} \
            --subset {params.subset} --threads {threads} \
            --outdir {params.outdir} --force \
            {input.r1} {input.r2} 2> {log}

        # FastQ Screen names outputs after the input stem (drops .fastq[.gz]/.fq[.gz]).
        # Canonicalise to the per-sample R1/R2 targets so they are deterministic.
        s1=$(basename {input.r1}); s1=${{s1%.gz}}; s1=${{s1%.fastq}}; s1=${{s1%.fq}}
        s2=$(basename {input.r2}); s2=${{s2%.gz}}; s2=${{s2%.fastq}}; s2=${{s2%.fq}}

        test -f "{params.outdir}/${{s1}}_screen.txt" || \
            {{ echo "ERROR: FastQ Screen output missing for R1 (stem=${{s1}})" >&2; exit 1; }}
        test -f "{params.outdir}/${{s2}}_screen.txt" || \
            {{ echo "ERROR: FastQ Screen output missing for R2 (stem=${{s2}})" >&2; exit 1; }}

        mv "{params.outdir}/${{s1}}_screen.txt"  {output.r1_txt}
        mv "{params.outdir}/${{s2}}_screen.txt"  {output.r2_txt}
        mv "{params.outdir}/${{s1}}_screen.html" {output.r1_html}
        mv "{params.outdir}/${{s2}}_screen.html" {output.r2_html}
        """

rule fastq_screen_genomes:
    """One-time download of the pre-indexed FastQ Screen reference panel
    (~30 GB: human, mouse, rat, Drosophila, worm, yeast, Arabidopsis, E. coli,
    rRNA, mitochondria, PhiX, Lambda, vectors, adapters). Writes a ready-to-use
    fastq_screen.conf. Deliberately NOT part of `rule all` — run it explicitly."""
    output:
        conf = config["fastq_screen"]["conf"]
    params:
        outdir = Path(config["fastq_screen"]["conf"]).parent.parent
    conda: "../envs/fastq_screen.yaml"
    log: RESULTS / "logs/fastq_screen/get_genomes.log"
    shell:
        r"""
        mkdir -p {params.outdir}
        fastq_screen --get_genomes --outdir {params.outdir} 2> {log}
        """
