# ORACLE RNA-seq — best-practice checklist

## Library design
1. ≥ 3 biological replicates per group is the floor for DESeq2.
2. Randomise batches across conditions; *never* run all Trt samples on one
   day and all Ctrl on another.
3. If batches are unavoidable, record `batch` in `samples.tsv` and include
   it in the design formula: `~ batch + condition`.

## Read QC
4. Run FastQC on raw reads; trim with fastp (Q20, min length 36).
5. Retention < 70% after trim = library is dying.

## Alignment
6. Use STAR `--twopassMode Basic` for splice-aware alignment with novel
   junction discovery (essential if doing isoform / StringTie analysis).
7. Mapping rate < 70% indicates contamination or wrong index.

## Strandedness
8. **Wrong strandedness silently halves counts.** Auto-detect via RSeQC
   `infer_experiment.py` (this pipeline does it for you). Verify the
   inferred values in `results/qc/strandedness.tsv` before quantification.

## Post-alignment QC
9. MarkDuplicates: > 30% duplicate rate suggests over-amplified library.
10. Picard `CollectRnaSeqMetrics`: `PCT_INTRONIC_BASES` should be small for
    polyA-selected mRNA; large = DNA contamination or unspliced reads.
11. RSeQC `geneBody_coverage`: should be roughly flat. 3' bias = degraded RNA;
    5' bias = library-prep artefact.
12. Qualimap RNA-seq: `5'-3' bias` between 0.8 and 1.3 is acceptable.

## DE analysis
13. Pre-filter genes with low counts (in this pipeline: `de.prefilter_*`).
14. Use `lfcShrink(type="ashr")` for ranking — raw LFC is biased high at
    low expression.
15. Use `padj`, not raw `pvalue`, for everything visualisation-related.
16. Single padj / LFC cutoff across volcano, heatmap, Venn, enrichment.
17. Plot dispersion (`plotDispEsts`) and Cook's distance — outlier samples
    show up here before they show up in PCA.
18. PCA-by-batch: if PC1 separates batches, add batch to the design.

## Enrichment
19. Run **both** over-representation (GO/KEGG on DEG set) and preranked GSEA
    (on shrunken LFC over the whole transcriptome). They answer different
    questions.
20. For each comparison, also run GO/KEGG on up-regulated and
    down-regulated sets separately; the global mix can mask direction.

## Reproducibility
21. `set.seed(1)` for any stochastic step (kmeans heatmap clustering, GSEA
    permutations, sva).
22. Save `sessionInfo()` to a file at the end of every run.
23. Lock conda env (`environment.lock.yml`) and R env (`renv::snapshot()`).
