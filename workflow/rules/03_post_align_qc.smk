# Stage 03 — Post-alignment QC: dedup, strandedness, gene-body coverage,
# library complexity, RNA-specific metrics. All outputs feed MultiQC.

rule picard_mark_duplicates:
    input:  bam = RESULTS / "bam/{sample}.Aligned.sortedByCoord.out.bam"
    output:
        bam = RESULTS / "bam/{sample}.markdup.bam",
        bai = RESULTS / "bam/{sample}.markdup.bam.bai",
        metrics = RESULTS / "qc/picard/{sample}.markdup.metrics.txt"
    threads: config["threads"]["picard"]
    resources:
        mem_mb = 18000          # -Xmx16g + JVM overhead; bounds concurrency via --resources
    conda: "../envs/picard.yaml"
    log: RESULTS / "logs/picard_markdup/{sample}.log"
    shell:
        r"""
        # STAR is not configured to emit @RG, and Picard 3.4 MarkDuplicates
        # throws a NullPointerException on reads with no read group. Inject a
        # per-sample @RG (ID=SM=LB=sample, single library per sample) before
        # marking duplicates so the canonical markdup.bam carries provenance.
        tmp_rg="{output.bam}.withrg.bam"
        samtools addreplacerg -@ {threads} \
            -r "ID:{wildcards.sample}" -r "SM:{wildcards.sample}" \
            -r "LB:{wildcards.sample}" -r "PL:ILLUMINA" \
            -o "$tmp_rg" {input.bam:q} 2> {log:q}

        # READ_NAME_REGEX=null disables optical-duplicate detection. RNA-seq has
        # huge duplicate sets at highly-expressed/rRNA loci, and the optical
        # finder is O(n^2) within a set (observed: a 278k-read set stalling for
        # hours). We only need the overall duplication rate for QC, not the
        # optical/PCR split, so skipping it is both correct and ~orders faster.
        picard -Xmx16g MarkDuplicates \
            I="$tmp_rg" O={output.bam:q} M={output.metrics:q} \
            REMOVE_DUPLICATES=false \
            READ_NAME_REGEX=null \
            VALIDATION_STRINGENCY=LENIENT 2>> {log:q}

        rm -f "$tmp_rg"
        samtools index -@ {threads} -o {output.bai:q} {output.bam:q}
        """

rule rseqc_infer_experiment:
    """Auto-detect strandedness. Output parsed by `infer_strandedness.py`."""
    input:
        bam = RESULTS / "bam/{sample}.Aligned.sortedByCoord.out.bam",
        bed = REF["bed12"]
    output: RESULTS / "qc/rseqc/{sample}.infer_experiment.txt"
    conda: "../envs/rseqc.yaml"
    log: RESULTS / "logs/rseqc_infer/{sample}.log"
    shell:
        r"""
        infer_experiment.py -i {input.bam:q} -r {input.bed:q} > {output:q} 2> {log:q}
        """

rule strandedness_summary:
    """Aggregate per-sample strandedness calls into one TSV consumed by featureCounts/Salmon/Picard."""
    input:
        per_sample = expand(RESULTS / "qc/rseqc/{sample}.infer_experiment.txt", sample=SAMPLE_IDS)
    output:
        tsv = RESULTS / "qc/strandedness.tsv"
    params:
        override = config["strandedness"]
    conda: "../envs/pandas.yaml"
    log: RESULTS / "logs/strandedness/summary.log"
    script: "../scripts/infer_strandedness.py"

rule rseqc_gene_body:
    input:
        bam = RESULTS / "bam/{sample}.markdup.bam",
        bed = REF.get("rseqc_housekeeping_bed", REF["bed12"])
    output:
        txt = RESULTS / "qc/rseqc/{sample}.geneBodyCoverage.txt",
        pdf = RESULTS / "qc/rseqc/{sample}.geneBodyCoverage.curves.pdf"
    params:
        prefix = lambda wc: str(RESULTS / f"qc/rseqc/{wc.sample}")
    conda: "../envs/rseqc.yaml"
    log: RESULTS / "logs/rseqc_gbc/{sample}.log"
    shell:
        r"""
        geneBody_coverage.py -i {input.bam:q} -r {input.bed:q} -o {params.prefix:q} 2> {log:q}
        """

rule rseqc_read_distribution:
    input:
        bam = RESULTS / "bam/{sample}.markdup.bam",
        bed = REF["bed12"]
    output: RESULTS / "qc/rseqc/{sample}.read_distribution.txt"
    conda: "../envs/rseqc.yaml"
    log: RESULTS / "logs/rseqc_rd/{sample}.log"
    shell: "read_distribution.py -i {input.bam:q} -r {input.bed:q} > {output:q} 2> {log:q}"

rule make_refflat:
    """Build a Picard-compatible refFlat from the species GTF (one-shot per run)."""
    input:
        gtf = REF["gtf"]
    output:
        refflat = REF.get("refflat", str(RESULTS / "refs" / "refFlat.txt"))
    conda: "../envs/ucsc.yaml"
    log: RESULTS / "logs/make_refflat/refflat.log"
    shell:
        r"""
        mkdir -p "$(dirname {output.refflat:q})"
        tmpgp=$(mktemp "{output.refflat}.genepred.XXXXXX")
        tmpout=$(mktemp "{output.refflat}.part.XXXXXX")
        trap 'rm -f "$tmpgp" "$tmpout"' EXIT
        gtfToGenePred -genePredExt {input.gtf:q} "$tmpgp" 2> {log:q}
        awk 'BEGIN{{OFS="\t"}} {{print $12,$1,$2,$3,$4,$5,$6,$7,$8,$9,$10}}' \
            "$tmpgp" > "$tmpout" 2>> {log:q}
        test -s "$tmpout" || {{ echo "ERROR: empty refFlat generated from {input.gtf}" >&2; exit 1; }}
        mv "$tmpout" {output.refflat:q}
        """

rule picard_rnaseq_metrics:
    input:
        bam = RESULTS / "bam/{sample}.markdup.bam",
        refflat = REF.get("refflat", str(RESULTS / "refs" / "refFlat.txt")),
        strand_summary = RESULTS / "qc/strandedness.tsv"
    output: RESULTS / "qc/picard/{sample}.rnaseq_metrics.txt"
    threads: config["threads"]["picard"]
    conda: "../envs/picard.yaml"
    log: RESULTS / "logs/picard_rnaseq/{sample}.log"
    shell:
        r"""
        # Picard CollectRnaSeqMetrics' getPairOrientation() throws on read pairs
        # whose mates map to different chromosomes (STAR chimOutType=WithinBAM
        # emits these). Pre-filter to primary alignments (-F 0x900 drops
        # secondary+supplementary) whose mate is on the same reference (RNEXT
        # "=") or unmapped/unpaired ("*"), so the collector only sees orientable
        # pairs. This also removes the ~100M secondary records, so it is faster.
        tmp_f="{output}.primary_samechr.bam"
        samtools view -h -@ {threads} -F 0x900 {input.bam:q} \
            | awk 'substr($1,1,1)=="@" || $7=="=" || $7=="*"' \
            | samtools view -b -@ {threads} -o "$tmp_f" - 2> {log:q}

        strand=$(awk -F '\t' -v sample="{wildcards.sample}" \
            '$1 == sample {{print $8; exit}}' {input.strand_summary:q})
        test -n "$strand" || {{ echo "ERROR: missing Picard strand flag for {wildcards.sample}" >&2; exit 1; }}

        picard CollectRnaSeqMetrics \
            I="$tmp_f" O={output:q} \
            REF_FLAT={input.refflat:q} \
            STRAND="$strand" \
            VALIDATION_STRINGENCY=LENIENT 2>> {log:q}

        rm -f "$tmp_f"
        """

rule qualimap_rnaseq:
    input:
        bam = RESULTS / "bam/{sample}.markdup.bam",
        gtf = REF["gtf"]
    output: RESULTS / "qc/qualimap/{sample}/qualimapReport.html"
    params: outdir = lambda wc: str(RESULTS / f"qc/qualimap/{wc.sample}")
    threads: config["threads"]["qualimap"]
    resources:
        mem_mb = 9000           # --java-mem-size=8G + overhead
    conda: "../envs/qualimap.yaml"
    log: RESULTS / "logs/qualimap/{sample}.log"
    shell:
        r"""
        # -outformat HTML is required for qualimap to emit qualimapReport.html
        # (the declared output + what MultiQC scans for). Without it, -outfile
        # makes qualimap write only a PDF, so the rule's output is never created.
        qualimap rnaseq -bam {input.bam:q} -gtf {input.gtf:q} \
            -outdir {params.outdir:q} -outfile {wildcards.sample:q} \
            -outformat HTML \
            -pe --java-mem-size=8G 2> {log:q}
        """

rule samtools_flagstat:
    input:  bam = RESULTS / "bam/{sample}.Aligned.sortedByCoord.out.bam"
    output: RESULTS / "qc/flagstat/{sample}.flagstat.txt"
    threads: config["threads"]["samtools"]
    conda: "../envs/samtools.yaml"
    log: RESULTS / "logs/flagstat/{sample}.log"
    shell: "samtools flagstat -@ {threads} {input.bam:q} > {output:q} 2> {log:q}"

rule bam_coverage:
    """Per-sample normalised bigWig via deepTools bamCoverage (BPM, bin=10 bp)."""
    input:
        bam = RESULTS / "bam/{sample}.markdup.bam"
    output:
        bw = RESULTS / "tracks/{sample}.bw"
    params:
        binsize   = 10,
        normalize = "BPM"
    threads: 8
    conda: "../envs/deeptools.yaml"
    log: RESULTS / "logs/bam_coverage/{sample}.log"
    shell:
        r"""
        bamCoverage --bam {input.bam:q} -o {output.bw:q} \
            --binSize {params.binsize} \
            --normalizeUsing {params.normalize} \
            --numberOfProcessors {threads} \
            --skipNonCoveredRegions \
            2> {log:q}
        """

rule preseq_complexity:
    """Library-complexity curve. Saturated curves = adequate sequencing depth."""
    input:
        bam = RESULTS / "bam/{sample}.Aligned.sortedByCoord.out.bam"
    output:
        lc = RESULTS / "qc/preseq/{sample}.lc_extrap.txt"
    conda: "../envs/preseq.yaml"
    log: RESULTS / "logs/preseq/{sample}.log"
    shell:
        r"""
        preseq lc_extrap -B {input.bam:q} -o {output.lc:q} 2> {log:q}
        """
