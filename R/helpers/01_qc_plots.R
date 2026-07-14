`%||%` <- function(a, b) if (!is.null(a)) a else b

# QC plotting helpers — library size, PCA (coloured by condition + batch),
# sample-distance, dispersion, Cook's distance.

plot_library_size <- function(dds, outdir, group) {
  if (!group %in% colnames(colData(dds)))
    stop("Library-size grouping column is absent from colData: ", group)
  df <- data.frame(sample = colnames(dds),
                   assigned_counts = colSums(counts(dds)),
                   group = colData(dds)[[group]])
  p <- ggplot(df, aes(x = reorder(sample, assigned_counts), y = assigned_counts, fill = group)) +
    geom_col() + coord_flip() +
    labs(title = "Assigned gene counts per sample", x = NULL,
         y = "featureCounts/tximport gene counts", fill = group) +
    theme_bw()
  ggsave(file.path(outdir, "QC_library_size.png"), p, width = 8, height = 6, dpi = 200)
  invisible(p)
}

plot_pca_by <- function(vsd, intgroup, ntop = 1000, title = NULL, outfile = NULL) {
  pca <- plotPCA(vsd, intgroup = intgroup, ntop = ntop, returnData = TRUE)
  pv  <- round(100 * attr(pca, "percentVar"))
  if (length(intgroup) > 1) {
    p <- ggplot(pca, aes(PC1, PC2, color = .data[[intgroup[1]]],
                         shape = .data[[intgroup[2]]], label = name))
  } else {
    p <- ggplot(pca, aes(PC1, PC2, color = .data[[intgroup[1]]], label = name))
  }
  p <- p +
    geom_point(size = 3) + ggrepel::geom_text_repel(size = 3, max.overlaps = 20) +
    xlab(paste0("PC1: ", pv[1], "%")) + ylab(paste0("PC2: ", pv[2], "%")) +
    coord_fixed() + theme_bw() +
    ggtitle(title %||% paste("PCA —", paste(intgroup, collapse = " / ")))
  if (!is.null(outfile)) ggsave(outfile, p, width = 9, height = 7, dpi = 200)
  invisible(p)
}

plot_sample_distance <- function(vsd, outfile) {
  d <- dist(t(assay(vsd)))
  m <- as.matrix(d)
  rownames(m) <- colnames(m) <- vsd$sample_id %||% colnames(vsd)
  png(outfile, width = 900, height = 800)
  pheatmap(m, clustering_distance_rows = d, clustering_distance_cols = d,
           col = colorRampPalette(rev(brewer.pal(9, "Blues")))(255),
           main = "Sample-to-sample distance")
  dev.off()
}

plot_dispersion <- function(dds, outfile) {
  png(outfile, width = 900, height = 700)
  plotDispEsts(dds, main = "DESeq2 dispersion estimates")
  dev.off()
}

plot_cooks_boxplot <- function(dds, outfile) {
  png(outfile, width = 900, height = 700)
  par(mar = c(8, 5, 4, 2))
  boxplot(log10(assays(dds)[["cooks"]]), las = 2,
          main = "Cook's distance per sample (log10)",
          ylab = "log10(Cook's)")
  dev.off()
}


plot_ma <- function(res, outfile, padj_cutoff = 0.05) {
  # MA plot — standard DESeq2 sanity check; significant points should mostly
  # cluster around log2FC=0 with a small tail of large effects at low expression.
  png(outfile, width = 900, height = 700, res = 130)
  DESeq2::plotMA(res, alpha = padj_cutoff, main = "MA plot (significant genes red)")
  dev.off()
}

plot_pvalue_histogram <- function(res, outfile) {
  # Healthy p-value histograms are roughly uniform with a spike near 0.
  # U-shape or hill-shape suggests model misspecification (batch, confounders).
  values <- res$pvalue[is.finite(res$pvalue)]
  if (length(values) == 0) {
    message("P-value histogram skipped: no finite p-values")
    return(invisible(NULL))
  }
  png(outfile, width = 900, height = 600, res = 130)
  hist(values, breaks = 50, col = "steelblue",
       main = "Raw p-value distribution", xlab = "p-value",
       sub = "uniform + small spike near 0 = healthy")
  dev.off()
}

flag_cooks_outliers <- function(dds, threshold = NULL) {
  # Return per-sample max Cook's distance; samples above 3*median are flagged.
  cd <- assays(dds)[["cooks"]]
  if (is.null(cd)) return(NULL)
  per_sample_max <- apply(cd, 2, max, na.rm = TRUE)
  thr <- threshold %||% (3 * median(per_sample_max, na.rm = TRUE))
  flagged <- names(per_sample_max)[per_sample_max > thr]
  list(per_sample_max = per_sample_max, threshold = thr, flagged = flagged)
}
