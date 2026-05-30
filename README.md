# ORACLE RNA-seq pipeline

End-to-end RNA-seq processing — paired-end FASTQ in, DESeq2-ready count matrix + DE results + GO/KEGG/GSEA in. Splice-aware alignment, novel transcript discovery, multi-species (human / mouse / rat), reproducible via Snakemake + conda + renv.

> Companion to the ORACLE program. Self-contained — can be used standalone for any RNA-seq project.

## What this pipeline does

```
FASTQ (paired-end)
  │
  │  01 FastQC + fastp                  Read QC, adapter/quality trim
  ▼
trimmed FASTQ
  │
  │  02 STAR --twopassMode Basic        Splice-aware alignment (novel junctions allowed)
  ▼
sorted BAM (+ junctions, chimeric)
  │
  │  03 MarkDup + RSeQC + Qualimap +    Post-alignment QC:
  │     Picard CollectRnaSeqMetrics     duplication, strandedness, 5'/3' bias,
  │     + samtools flagstat             gene body coverage, mapping rate
  │
  ├──▶ 04 featureCounts                 Gene-level read counts (DESeq2-ready)
  │
  ├──▶ 05 Salmon (optional)             Transcript-level quants (isoform DE / tximport)
  │
  ├──▶ 06 StringTie --merge             Novel transcript assembly + merged annotation
  │
  ├──▶ 07 export_for_r.py               counts.tsv + tx2gene.tsv + metadata.tsv → R/
  │
  ├──▶ 08 MultiQC                       Aggregate HTML report
  │
  └──▶ 09 deseq2_pipeline.R             DESeq2 + lfcShrink + GO + KEGG + GSEA + plots
```

## Why these choices

| Step | Tool | Why |
|---|---|---|
| Alignment | **STAR 2.7+** with `--twopassMode Basic` | Splice-aware, novel junctions; two-pass mode auto-rebuilds index with discovered junctions for accurate quantification. HISAT2 is supported as an alternative (config flag) for low-RAM machines. |
| Strandedness | **RSeQC `infer_experiment.py`** auto-detect | Wrong strand setting silently halves your counts — auto-inferring removes that risk. |
| Counts | **featureCounts (Subread)** | Fastest accurate gene-level counter; output is exactly what DESeq2 / edgeR expect. |
| Transcript quant | **Salmon** (selective alignment) | Bias-corrected, fast; the right input for isoform-level DE via tximport / DRIMSeq. |
| Novel transcripts | **StringTie 2 + StringTie --merge** | De novo transcript assembly per sample, merged to a unified annotation, then `gffcompare` to flag novel vs. known. |
| Post-align QC | **Qualimap rnaseq + RSeQC + Picard CollectRnaSeqMetrics** | Three orthogonal QC views; MultiQC aggregates them. |
| Workflow | **Snakemake 8.x** | Same orchestrator as the rest of the ORACLE program; reproducible DAG. |
| Env | **mamba/micromamba + conda-forge + bioconda** | Pinned `environment.yml` + `environment.lock.yml` for reproducibility. |
| R env | **renv** | Lockfile for R packages, similar role to conda lock. |
| DE | **DESeq2 + `lfcShrink(type="ashr")`** | Shrinkage gives stable rankings; the bare `log2FoldChange` is biased high at low counts. |
| Enrichment | **clusterProfiler + fgsea** | Over-representation (GO/KEGG) **and** preranked GSEA, multi-species via OrgDb auto-dispatch. |

## Species supported

Configured in `config/species.yaml` — switch by changing one config field.

| Species | STAR index | featureCounts GTF | OrgDb (R) | KEGG org code |
|---|---|---|---|---|
| Human | GRCh38 / GENCODE v46 | Gencode v46 primary | `org.Hs.eg.db` | `hsa` |
| Mouse | GRCm39 / GENCODE vM34 | Gencode vM34 primary | `org.Mm.eg.db` | `mmu` |
| Rat   | mRatBN7.2 / Ensembl 112 | Ensembl 112 | `org.Rn.eg.db` | `rno` |

Adding a fourth species is a single config-block addition.

## Layout

```
oracle-rnaseq/
├── README.md, LICENSE, CITATION.cff, .gitignore, .gitattributes
├── environment.yml, setup_env.sh
├── config/
│   ├── config.yaml                  # pipeline parameters
│   ├── samples.tsv                  # sample sheet
│   └── species.yaml                 # per-species reference paths
├── workflow/
│   ├── Snakefile
│   ├── rules/
│   │   ├── 01_qc_raw.smk            # FastQC + fastp
│   │   ├── 02_align_star.smk        # STAR two-pass
│   │   ├── 03_post_align_qc.smk     # MarkDup + RSeQC + Qualimap + Picard
│   │   ├── 04_quant_featurecounts.smk
│   │   ├── 05_quant_salmon.smk
│   │   ├── 06_stringtie.smk         # novel transcript discovery + merge
│   │   ├── 07_export_for_r.smk
│   │   ├── 08_multiqc.smk
│   │   └── 09_run_r.smk
│   └── scripts/
│       ├── utils.py
│       ├── infer_strandedness.py
│       ├── make_counts_for_r.py
│       └── merge_stringtie_gtf.py
├── R/
│   ├── deseq2_pipeline.R            # corrected + extended DESeq2 + GO/KEGG/GSEA
│   ├── helpers/                     # modular helpers
│   │   ├── 00_pkg_mgmt.R
│   │   ├── 01_qc_plots.R
│   │   ├── 02_de_helpers.R
│   │   ├── 03_enrichment.R
│   │   └── 04_species_config.R
│   └── renv.lock                    # R package versions
├── docs/
│   ├── BEST_PRACTICES.md
│   ├── R_SCRIPT_AUDIT.md            # full audit of original script
│   └── HOW_TO_RUN.md
├── .vscode/
└── scripts/git_bootstrap.ps1
```

## Install

```bash
# 1. Conda tooling
mamba env create -f environment.yml -n oracle-rnaseq
mamba activate oracle-rnaseq

# 2. R packages (separate, R-side)
Rscript -e "if (!requireNamespace('renv')) install.packages('renv'); renv::restore()"
```

## Run

```bash
mamba activate oracle-rnaseq

# Inspect the DAG
snakemake -n --configfile config/config.yaml

# Full pipeline
snakemake --cores 32 --configfile config/config.yaml --use-conda

# Just the upstream (stop after counts ready for R)
snakemake --cores 32 export_for_r

# Just the R analysis (if counts already exist)
snakemake --cores 4 run_r
```

## License

MIT — see [`LICENSE`](LICENSE).

## Contact

Anil Challagandla — challagandla.anil@gmail.com
