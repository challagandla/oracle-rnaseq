# Third-party tools, data & licenses

The ORACLE RNA-seq pipeline's own code is **MIT** (see `LICENSE`). It **bundles no third-party
source code and no reference/annotation data** — every tool is installed via conda/bioconda and
invoked as a separate process, and all reference genomes/annotations are **downloaded at run time**
by `resources/download_references.sh`. Calling a separate program is not a derivative work, so the
MIT license on this pipeline is unaffected by the licenses of the tools it orchestrates (including
GPL tools — see note below).

This document records the licenses of those dependencies and flags **use restrictions that pass
through to you, the user**, depending on how you use the pipeline.

## ⚠️ Headline: restrictions that affect commercial use

| Dependency | Used by | Terms |
|---|---|---|
| **KEGG** (pathway data) | `enrichKEGG`, `gseKEGG`, `pathview` in `R/helpers/03_enrichment.R` | © Kanehisa Laboratories. **Free for academic / non-commercial use; commercial use requires a paid license** (Pathway Solutions Inc.). KEGG also restricts automated/bulk API access. |
| **UCSC Genome Browser tools** | `ucsc-gtftogenepred` (stage 03 refFlat) | Source/utilities are **free for academic, non-profit and personal use; commercial use requires a license** from The Regents of the University of California. |

If you run the pipeline **commercially**, either obtain the appropriate KEGG/UCSC licenses, or
disable the KEGG enrichment step (GO-only enrichment has no such restriction) and replace the UCSC
refFlat step. For academic / non-commercial research, no action is needed beyond citing the sources.

## Bioinformatics tools (installed via conda; invoked, not bundled)

| Tool | License | Notes |
|---|---|---|
| STAR | MIT | aligner |
| Salmon | GPL-3.0 | transcript quant |
| Subread / featureCounts | GPL-3.0 | gene counts |
| samtools / htslib | MIT/Expat | |
| Picard | MIT | |
| fastp | MIT | trimming |
| FastQC | GPL-3.0 | |
| RSeQC | GPL | strandedness / QC |
| Qualimap | GPL | QC |
| MultiQC | GPL-3.0 | report aggregation |
| StringTie | MIT | assembly |
| gffcompare | MIT | |
| preseq | GPL-3.0 | complexity |
| deepTools | GPL-3.0 | coverage |
| HISAT2 (installed, not active) | GPL-3.0 | future aligner option |
| UCSC `gtfToGenePred` | **UCSC license** | see headline table |

**On the GPL tools:** the pipeline calls them as independent executables (Snakemake rules), which is
mere aggregation, not linking — it does **not** place this MIT-licensed pipeline under the GPL and
imposes no copyleft obligation on it. (Per the GNU GPL FAQ on aggregation / separate programs.)

## R / Bioconductor packages (invoked within R; not redistributed)

DESeq2 (LGPL ≥3), tximport (GPL ≥2), clusterProfiler (Artistic-2.0), fgsea (MIT), pathview (GPL-3),
AnnotationDbi & `org.{Hs,Mm,Rn}.eg.db` (Artistic-2.0), ggplot2 (MIT), ComplexHeatmap (MIT),
EnhancedVolcano (GPL-3), pheatmap (GPL-2), eulerr (GPL-3), and supporting tidyverse packages
(MIT/GPL). All installed from CRAN/Bioconductor and loaded at run time; none are redistributed here.

## Reference & annotation data (downloaded at run time; not redistributed)

| Data | Source | Terms |
|---|---|---|
| GRCh38 / GENCODE v46 (human) | GENCODE (EBI) | Open; no restriction. Cite GENCODE. |
| GRCm39 / GENCODE vM34 (mouse) | GENCODE (EBI) | Open; no restriction. |
| mRatBN7.2 / Ensembl 112 (rat) | Ensembl | Open (no restriction). |
| **KEGG** pathways (`hsa`/`mmu`/`rno`) | KEGG REST API | See headline table — academic-only / commercial license required. |
| Gene Ontology (via OrgDb / clusterProfiler) | Gene Ontology Consortium | CC BY 4.0 — free with attribution; cite GO. |

## Bottom line
No **code-incorporation** license conflict exists: this MIT pipeline bundles no third-party code or
data and only invokes external programs. The two operative constraints are **content licenses** —
**KEGG** and **UCSC tools** are academic / non-commercial unless you obtain a commercial license.
Everything else (GENCODE/Ensembl references, Gene Ontology, the bioinformatics tools) is freely usable
with citation.
