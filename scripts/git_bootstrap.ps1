# Run from D:\Claude\oracle-rnaseq (or wherever you extract the repo).
$ErrorActionPreference = "Stop"
if (Test-Path .git) { Remove-Item -Recurse -Force .git }
git init -b main
git config user.email "challagandla.anil@gmail.com"
git config user.name  "Anil Challagandla"
git add -A
git commit -m "Initial commit — ORACLE RNA-seq pipeline

Snakemake + R workflow for RNA-seq processing:
- FastQC + fastp + STAR (twopass, splice-aware) + RSeQC/Qualimap/Picard
- featureCounts (gene-level) + Salmon (transcript-level)
- StringTie + gffcompare for novel-transcript discovery
- DESeq2 + lfcShrink (ashr) + GO/KEGG/GSEA, metadata-driven design
- Multi-species (human / mouse / rat), config-driven comparisons

License: MIT"
gh repo create oracle-rnaseq --private --source=. --remote=origin --description "ORACLE RNA-seq pipeline — STAR + DESeq2 + GSEA, multi-species, metadata-driven design"
git push -u origin main
gh repo view --web
