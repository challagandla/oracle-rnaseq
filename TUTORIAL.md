# ORACLE RNA-seq Pipeline — Step-by-Step Tutorial

From raw paired-end FASTQ to a full differential-expression analysis with
GO/KEGG/GSEA enrichment. Each step explains **what it does**, **why it matters**,
and **what to check**.

---

## Table of Contents
1. [Overview](#1-overview)
2. [Install](#2-install)
3. [Download references](#3-download-references)
4. [Sample sheet](#4-sample-sheet)
5. [Configure](#5-configure)
6. [Run](#6-run)
7. [Step walkthrough](#7-step-walkthrough)
8. [Outputs](#8-outputs)
9. [Differential expression deep-dive](#9-differential-expression-deep-dive)
10. [Troubleshooting](#10-troubleshooting)
11. [FAQ](#11-faq)

---

## 1. Overview

```
FASTQ (paired-end)
   │ 01  FastQC + fastp            read QC + adapter/quality trim
   ▼
trimmed FASTQ
   │ 02  STAR --twopassMode Basic  splice-aware alignment
   ▼
sorted BAM
   │ 03  MarkDup + RSeQC + Qualimap + Picard + preseq + flagstat
   │     └─ strandedness auto-detected → results/qc/strandedness.tsv
   ├─▶ 04 featureCounts            gene-level counts (strand-aware)
   ├─▶ 05 Salmon                   transcript-level quants
   ├─▶ 06 StringTie + gffcompare   novel transcript discovery
   ├─▶ 07 export_for_r             counts.tsv + metadata.tsv + tx2gene.tsv
   ├─▶ 08 MultiQC                  aggregated HTML QC report
   └─▶ 09 deseq2_pipeline.R        DESeq2 + lfcShrink + GO/KEGG/GSEA + plots
```

| Final output | What it is |
|--------------|-----------|
| `results/r_outputs/DE_<comparison>.csv` | DESeq2 results (shrunken log2FC, padj) |
| `results/r_outputs/*_GO_*.csv`, `*_KEGG.csv`, `*_GSEA_*.csv` | Enrichment |
| `results/r_outputs/Volcano_*.png`, `Heatmap_*.png`, `QC_*.png` | Figures |
| `results/multiqc/multiqc_report.html` | All QC in one report |
| `results/stringtie/gffcompare.stats` | Novel vs known transcript summary |

---

## 2. Install

Requirements: Linux, ≥ 32 GB RAM (STAR index build ≈ 30 GB), ≥ 100 GB disk.

```bash
git clone https://github.com/challagandla/oracle-rnaseq.git
cd oracle-rnaseq

bash setup_env.sh            # builds conda env (Python + R + Bioconductor)
mamba activate oracle-rnaseq

# verify
snakemake --version
STAR --version
Rscript -e 'library(DESeq2); cat("DESeq2 OK\n")'
```

---

## 3. Download references

```bash
mamba activate oracle-rnaseq

bash resources/download_references.sh human            # default
bash resources/download_references.sh human mouse rat  # multiple
THREADS=16 bash resources/download_references.sh human # faster
```

Produces, under `resources/<species>/`: genome FASTA, GTF, transcriptome FASTA,
STAR index, Salmon decoy-aware index, BED12 (RSeQC), tx2gene, chrom.sizes.
The Picard refFlat is built automatically per-run by the `make_refflat` rule.

After it finishes, confirm the paths in `config/species.yaml` (they match the
script's output layout by default).

---

## 4. Sample sheet

Edit `config/samples.tsv` (tab-separated). Required columns: `sample_id`,
`fastq_r1`, `fastq_r2`. Add any metadata columns you want to use in the design
(`condition`, `batch`, `timepoint`, `sex`, …).

```tsv
sample_id     condition  batch  fastq_r1                           fastq_r2
CtrlY_R1      CtrlY      A      data/fastq/CtrlY_R1_R1.fastq.gz    data/fastq/CtrlY_R1_R2.fastq.gz
CtrlY_R2      CtrlY      A      data/fastq/CtrlY_R2_R1.fastq.gz    data/fastq/CtrlY_R2_R2.fastq.gz
CtrlY_R3      CtrlY      B      data/fastq/CtrlY_R3_R1.fastq.gz    data/fastq/CtrlY_R3_R2.fastq.gz
TrtX_R1       TrtX       A      data/fastq/TrtX_R1_R1.fastq.gz     data/fastq/TrtX_R1_R2.fastq.gz
TrtX_R2       TrtX       A      data/fastq/TrtX_R2_R1.fastq.gz     data/fastq/TrtX_R2_R2.fastq.gz
TrtX_R3       TrtX       B      data/fastq/TrtX_R3_R1.fastq.gz     data/fastq/TrtX_R3_R2.fastq.gz
```

> **Minimum 3 replicates per group.** DESeq2 needs ≥ 2; 3+ gives reliable
> dispersion estimates.

---

## 5. Configure

Edit `config/config.yaml`. The settings you most likely touch:

```yaml
species: "human"                 # human | mouse | rat (key into species.yaml)

de:
  design_formula: "~ condition"  # or "~ batch + condition"
  reference_level: "CtrlY"       # denominator / control level
  batch_column: "batch"          # inspected in QC PCA
  comparisons:
    - name: "TrtX_vs_CtrlY"
      factor: "condition"
      numerator: "TrtX"
      denominator: "CtrlY"
  padj_cutoff: 0.05
  lfc_cutoff: 1.0
  shrink_method: "ashr"          # ashr works with arbitrary contrasts

featurecounts:
  attribute: "gene_id"           # gene_id → ENSEMBL ; gene_name → SYMBOL
enrichment:
  gene_id_type: "ENSEMBL"        # MUST match featurecounts.attribute

strandedness: "auto"             # auto-detect; or unstranded|forward|reverse
```

> ⚠️ **The #1 config mistake**: setting `featurecounts.attribute: gene_name` but
> leaving `enrichment.gene_id_type: ENSEMBL` (or vice versa). Enrichment then
> maps zero genes. Keep them consistent.

---

## 6. Run

```bash
mamba activate oracle-rnaseq

# Dry-run first (shows the plan)
snakemake -s workflow/Snakefile -n --configfile config/config.yaml

# DAG
snakemake -s workflow/Snakefile --dag --configfile config/config.yaml | dot -Tsvg > dag.svg

# Full run
snakemake -s workflow/Snakefile --cores 32 --configfile config/config.yaml --use-conda

# Stop after counts are ready for R
snakemake -s workflow/Snakefile --cores 32 export_for_r --configfile config/config.yaml

# Just the R analysis (counts already exist)
snakemake -s workflow/Snakefile --cores 4 run_r --configfile config/config.yaml

# Resume after a failure
snakemake -s workflow/Snakefile --cores 32 --configfile config/config.yaml --rerun-incomplete
```

Convenience targets: `qc_raw`, `align_star`, `quant`, `novel_transcripts`,
`export_for_r`, `multiqc`, `run_r`.

---

## 7. Step walkthrough

**01 — Read QC + trimming.** FastQC reports quality/adapter content; fastp trims
adapters and low-quality bases. *Check*: post-trim per-base quality ≥ Q20,
adapter content near zero.

**02 — STAR two-pass alignment.** `--twopassMode Basic` discovers novel junctions
in pass 1, re-aligns using them in pass 2 for accurate quantification.
*Check*: `bam/<sample>.Log.final.out` → uniquely mapped ≥ 80%.

**03 — Post-alignment QC + strandedness.** MarkDuplicates flags duplicates;
RSeQC `infer_experiment.py` auto-detects strandedness (written to
`results/qc/strandedness.tsv` and consumed by featureCounts + Picard); Qualimap,
gene-body coverage, read distribution, preseq complexity, and flagstat give
orthogonal QC. *Check*: strandedness label; flat 5'/3' gene-body coverage.

**04 — featureCounts.** Gene-level counts with the auto-detected strand flag
(`-s 0/1/2`). A wrong strand setting silently halves counts — auto-detection
removes that risk.

**05 — Salmon.** Selective alignment with GC/seq-bias correction → transcript
quants for isoform analysis (tximport).

**06 — StringTie + gffcompare.** Per-sample de novo assembly → `--merge` →
`gffcompare` classifies novel vs known transcripts.

**07 — Export for R.** Merges per-sample counts → `counts.tsv`; emits
`metadata.tsv` and `tx2gene.tsv`.

**08 — MultiQC.** Aggregates every QC tool into one HTML.

**09 — DESeq2 + enrichment.** Builds the DESeqDataSet, sets the reference level,
prefilters low-count genes, runs `DESeq()`, applies `lfcShrink()`, writes DE
tables + VST/normalized counts + PCA/volcano/MA/heatmap/dispersion/Cook's plots,
then GO (over-representation), KEGG, and preranked GSEA.

---

## 8. Outputs

```
results/
├── trimmed/                fastp-trimmed FASTQs
├── bam/                    STAR BAM + Log.final.out + markdup BAM
├── counts/                 featureCounts per sample
├── salmon/<sample>/        quant.sf
├── stringtie/              merged.gtf + gffcompare.*
├── tracks/                 per-sample bigWig (deepTools)
├── qc/                     fastqc, fastp, picard, rseqc, qualimap, preseq,
│                           flagstat, strandedness.tsv
├── r_inputs/               counts.tsv, metadata.tsv, tx2gene.tsv
├── multiqc/multiqc_report.html
└── r_outputs/
    ├── DE_<comparison>.csv         shrunken log2FC + padj
    ├── normalised_counts.csv
    ├── Volcano_*.png, MA_*.png, Heatmap_*.png
    ├── QC_PCA_*.png, QC_sample_distance.png, QC_dispersion.png, QC_cooks*.png
    ├── *_GO_BP.csv, *_GO_MF.csv, *_GO_CC.csv, *_KEGG.csv, *_GSEA_GO_BP.csv
    ├── analysis_summary.csv
    └── sessionInfo.txt             reproducibility log
```

### Key file: `DE_<comparison>.csv`

| Column | Meaning |
|--------|---------|
| (row name) | Gene ID (matches `featurecounts.attribute`) |
| `baseMean` | Mean normalized count across samples |
| `log2FoldChange` | **Shrunken** log2 fold-change (numerator/denominator) |
| `pvalue` | Wald test p-value |
| `padj` | BH-adjusted p-value — **use this for significance** |

Significant genes: `padj < 0.05` and `abs(log2FoldChange) > 1`.

---

## 9. Differential expression deep-dive

**Control for batch:**
```yaml
de:
  design_formula: "~ batch + condition"   # variable of interest LAST
  reference_level: "CtrlY"
```
DESeq2 estimates and removes the batch effect from the condition comparison.

**Shrinkage** (`shrink_method`): `ashr` (default, works with `contrast=`),
`apeglm` (needs `coef=`), `normal` (legacy). Shrinkage pulls noisy low-count
fold-changes toward zero so ranked lists (used by GSEA) are stable.

**Surrogate variables:** set `de.use_sva: true` to detect and adjust for
unmodelled batch effects automatically (adds SV1…SVn to the design).

---

## 10. Troubleshooting

**R analysis fails sourcing `03_enrichment.R`** — fixed: helper functions are now
`.normalise_ids` / `.map_to_entrez` (R identifiers cannot start with `_`). Pull
latest `main`.

**Strandedness wrong / counts near zero** — check
`results/qc/strandedness.tsv`. Override with `strandedness: reverse` (or
`forward`/`unstranded`) in config.

**`enrichGO`/`bitr` maps zero genes** — `enrichment.gene_id_type` does not match
your IDs. `gene_id` → `ENSEMBL`; `gene_name` → `SYMBOL`. Version suffixes
(`ENSG….12`) are stripped automatically.

**STAR index out of memory** — needs ~30 GB RAM. Build on a high-memory node, or
lower `--genomeSAindexNbases` for small genomes.

**DESeq2 "every gene contains at least one zero"** — too few samples survive
prefiltering; lower `de.prefilter_min_count` or check counts loaded
(`head results/r_inputs/counts.tsv`).

---

## 11. FAQ

**Run only the R analysis on external counts?** Place `counts.tsv` and
`metadata.tsv` in `results/r_inputs/`, then `snakemake ... run_r`. Or call
`Rscript R/deseq2_pipeline.R --counts ... --metadata ... --config ... --outdir ...`.

**Add a fourth species?** Add a block to `config/species.yaml` (star_index, gtf,
transcripts_fasta, salmon_index, bed12, tx2gene, orgdb, kegg_org, assembly),
add the URLs to `resources/download_references.sh`, and set `species:` in config.

**Single-end reads?** The rules assume paired-end. Drop the `-2`/`r2` arguments in
`fastp_trim`, `star_align`, `salmon_quant`, and remove `-p --countReadPairs` from
featureCounts.

**Where is the reproducibility record?** `results/r_outputs/sessionInfo.txt`
(R + package versions) and `environment.lock.yml` (exact conda environment).
