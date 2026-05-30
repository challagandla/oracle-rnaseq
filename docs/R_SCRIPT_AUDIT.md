# Audit of the original `corrected_code.R` (Anil, May 2026)

Found 25 issues; the new `R/deseq2_pipeline.R` fixes every critical one and
removes hardcoded assumptions in favour of metadata-driven design.

## Critical (silently produces wrong results)

1. **`coldata <- as.matrix(metadata)` (L74)** — coerces all columns to character,
   breaking factor levels and `relevel()`. Fixed: keep as data.frame and convert
   only the design variables to factors.
2. **`rownames(metadata)` never set** — DESeq2 falls back to positional sample
   matching, which can silently mislabel samples. Fixed: `rownames(metadata) <-
   metadata$sample_id` + `stopifnot(all(rownames(metadata) == colnames(counts)))`.
3. **Volcano filters on raw `pvalue`, not `padj`** — admits ~100 false discoveries
   per 20k-gene transcriptome at p < 0.005. Fixed: `y = "padj"`, `pCutoff = 0.05`.
4. **Pre-filter `rowSums >= 10`** is too lenient. Fixed:
   `rowSums(counts(dds) >= 10) >= smallest_group_size`.
5. **`relevel()` is dead code** when using `contrast=c(...)`. Removed; now used
   only when needed and made explicit via config `de.reference_level`.
6. **Typo `TxDb.Mmusculus.UCSC.mm39.refGen`** in install list — silently breaks
   on a fresh machine. Removed entirely; use `org.*.eg.db` only.

## Important best-practice gaps

7. **No `lfcShrink()`** — added with `ashr` default (works with arbitrary
   contrasts).
8. **`vst(blind=FALSE)` used for QC plots** — now two transforms: blind for PCA
   /sample-dist, design-aware for DE viz.
9. **`DESeq()` called after `vst()`** — reorder so DESeq runs first.
10. **L3 comment "Ch5 vs WT5"** vs L165 analysing Ch10/Ch15/Ch28 — header was
    wrong. Now no hardcoded names; comparisons are config-driven.
11. **No Cook's distance / dispersion plot** — both added to QC suite.
12. **No library-size barplot** — added.
13. **`fgsea` loaded but never used** — added preranked GSEA on shrunken LFC,
    GO BP + KEGG.
14. **Inconsistent cutoffs across volcano / heatmap / Venn / GO** — now single
    source of truth in `config.yaml` (`de.padj_cutoff`, `de.lfc_cutoff`).
15. **Hardcoded `org.Mm.eg.db` / KEGG `mmu`** — replaced with species
    auto-dispatch driven by `config.yaml` `species` key and `species.yaml`.
16. **`bitr()` silently drops genes** — handled: NA-omit and dedup in fc vector
    used for GSEA / pathview.

## Cosmetic

20–25: typos, dead code, mixed pluralisations — all cleaned.

## What the new script does instead

- **Metadata-driven design**: `~ condition`, `~ batch + condition`, interactions
  all configurable.
- **Auto-detect batch effect risk**: PCA coloured by both `condition` and
  `batch` column; optional SVA to detect unmodelled surrogate variables.
- **Generic comparisons block**: any number of contrasts via `de.comparisons:`
  in config — no hardcoded `Ch10 vs WT10` anywhere.
- **Reproducibility**: `set.seed(1)` early; `sessionInfo()` saved per run.
- **Multi-species**: human / mouse / rat via OrgDb / KEGG org auto-dispatch.
