# ORACLE RNA-seq pipeline

End-to-end RNA-seq processing — paired-end FASTQ in, DESeq2-ready count matrix + DE results + GO/KEGG/GSEA in. Splice-aware alignment, novel transcript discovery, multi-species (human / mouse / rat), reproducible via Snakemake + conda/mamba.

> Companion to the ORACLE program. Self-contained — can be used standalone for any RNA-seq project.

✅ **New here? Start with the [step-by-step tutorial →](TUTORIAL.md)**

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
  ├──▶ 06 StringTie + gffcompare        Novel transcript assembly + annotation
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
| Alignment | **STAR 2.7+** with `--twopassMode Basic` | Splice-aware, novel junctions; two-pass mode auto-rebuilds index with discovered junctions for accurate quantification. |
| Strandedness | **RSeQC `infer_experiment.py`** auto-detect | Wrong strand setting silently halves your counts — auto-inferring removes that risk. |
| Counts | **featureCounts (Subread)** | Fastest accurate gene-level counter; output is exactly what DESeq2 / edgeR expect. |
| Transcript quant | **Salmon** (selective alignment) | Bias-corrected, fast; the right input for isoform-level DE via tximport / DRIMSeq. |
| Novel transcripts | **StringTie 2 + StringTie --merge + gffcompare** | De novo transcript assembly per sample, merged to a unified annotation, then compared to reference. |
| Post-align QC | **Qualimap rnaseq + RSeQC + Picard CollectRnaSeqMetrics** | Three orthogonal QC views; MultiQC aggregates them. |
| Workflow | **Snakemake 8.x** | Same orchestrator as the rest of the ORACLE program; reproducible DAG. |
| Env | **mamba/micromamba + conda-forge + bioconda** | Pinned `environment.yml` and generated `environment.lock.yml` for reproducibility. |
| DE | **DESeq2 + `lfcShrink(type="ashr")`** | Shrinkage gives stable rankings; the bare `log2FoldChange` is biased high at low counts. |
| Enrichment | **clusterProfiler + fgsea** | Over-representation (GO/KEGG) and preranked GSEA, multi-species via OrgDb auto-dispatch. |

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
├── Snakefile                         # root wrapper → workflow/Snakefile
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
│   │   ├── 06_stringtie.smk         # novel transcript discovery + merge + gffcompare
│   │   ├── 07_export_for_r.smk
│   │   ├── 08_multiqc.smk
│   │   └── 09_run_r.smk
│   ├── envs/                       # per-rule conda envs (enable with --use-conda)
│   └── scripts/
│       ├── utils.py
│       ├── infer_strandedness.py
│       └── make_counts_for_r.py
├── R/
│   ├── deseq2_pipeline.R            # DESeq2 + GO/KEGG/GSEA
│   └── helpers/
│       ├── 00_pkg_mgmt.R
│       ├── 01_qc_plots.R
│       ├── 02_de_helpers.R
│       ├── 03_enrichment.R
│       └── 04_species_config.R
├── docs/
│   ├── BEST_PRACTICES.md
│   ├── R_SCRIPT_AUDIT.md
│   └── HOW_TO_RUN.md
├── .vscode/
└── scripts/git_bootstrap.ps1
```

## Download references

Build genomes + indexes before the first run:

```bash
mamba activate oracle-rnaseq
bash resources/download_references.sh human    # or: human mouse rat
```

The Picard refFlat is built automatically per-run (`make_refflat`).

## Install

```bash
# Conda/mamba environment, including R + Bioconductor packages
bash setup_env.sh
mamba activate oracle-rnaseq
```

## Run

```bash
mamba activate oracle-rnaseq

# Inspect the DAG from repository root
snakemake -s workflow/Snakefile -n --configfile config/config.yaml

# Full pipeline
snakemake -s workflow/Snakefile --cores 32 --configfile config/config.yaml --use-conda

# Just the upstream (stop after counts ready for R)
snakemake -s workflow/Snakefile --cores 32 export_for_r --configfile config/config.yaml

# Just the R analysis (if counts already exist)
snakemake -s workflow/Snakefile --cores 4 run_r --configfile config/config.yaml
```

## Important configuration notes

- `featurecounts.attribute` defaults to `gene_id`, so enrichment defaults to `enrichment.gene_id_type: ENSEMBL`.
- If you change `featurecounts.attribute` to `gene_name`, also set `enrichment.gene_id_type: SYMBOL`.
- STAR is the implemented production aligner. HISAT2 is installed for future extension/manual use but is not an active Snakemake branch yet.

## Two ways to provide software

1. **One monolithic env (simplest):** `bash setup_env.sh` builds the full `environment.yml` and you run with everything on `PATH` — no `--use-conda`.
2. **Per-rule conda envs (most reproducible):** each rule declares its own small env under `workflow/envs/`. Add `--use-conda` to the `snakemake` command and Snakemake creates/activates the right env per rule. This is what `--lint` recommends and what makes the workflow portable to any machine.

## License & usage

The pipeline's **own code is MIT** — see [`LICENSE`](LICENSE).

It bundles no third-party source code or reference data; all tools are installed via conda and all
references are downloaded at run time, so the MIT license is unaffected by the (including GPL)
licenses of the tools it orchestrates. Full tool/data license breakdown:
[`THIRD_PARTY_LICENSES.md`](THIRD_PARTY_LICENSES.md).

> ⚠️ **Two content licenses restrict commercial use:**
> - **KEGG** (used by `enrichKEGG`/`gseKEGG`/`pathview`) is © Kanehisa Laboratories — free for
>   **academic / non-commercial** use; **commercial use requires a license**.
> - **UCSC tools** (`gtfToGenePred`) are free for academic/non-profit; commercial use requires a UCSC license.
>
> For academic/non-commercial research, just cite the sources. For commercial use, obtain those
> licenses or disable the KEGG step (GO-only enrichment is unrestricted) and the UCSC refFlat step.

## Contact

Anil Challagandla — challagandla.anil@gmail.com
