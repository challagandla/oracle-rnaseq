# DE helper functions — contrast extraction, lfcShrink dispatch, volcano, heatmap.

extract_contrast <- function(dds, comp, shrink_method = "ashr") {
  fac <- comp$factor
  num <- comp$numerator
  den <- comp$denominator
  res <- results(dds, contrast = c(fac, num, den), independentFiltering = TRUE)
  # Shrinkage: ashr supports arbitrary contrasts; apeglm only with coef=
  shr <- tryCatch(
    lfcShrink(dds, contrast = c(fac, num, den), res = res, type = shrink_method),
    error = function(e) {
      message("lfcShrink failed (", e$message, ") — returning unshrunk LFC.")
      res
    }
  )
  shr
}

volcano_plot <- function(res, title, outfile,
                         padj_cutoff = 0.05, lfc_cutoff = 1) {
  clean <- res[!is.na(res$log2FoldChange) & !is.na(res$padj), ]
  if (nrow(clean) == 0) { message("No data for ", title); return(invisible(NULL)) }
  lfc_max <- max(abs(clean$log2FoldChange), na.rm = TRUE)
  x_lim   <- c(-lfc_max * 1.05, lfc_max * 1.05)
  min_padj <- min(clean$padj[clean$padj > 0], na.rm = TRUE)
  y_lim   <- c(0, min(-log10(min_padj) * 1.1, 300))
  v <- EnhancedVolcano(clean,
                       lab = rownames(clean),
                       x = "log2FoldChange", y = "padj",
                       title = title,
                       pCutoff = padj_cutoff, FCcutoff = lfc_cutoff,
                       pointSize = 1.6, labSize = 4.0,
                       selectLab = NULL,
                       col = c("grey50", "forestgreen", "royalblue", "red2"),
                       colAlpha = 0.7,
                       drawConnectors = FALSE,
                       xlim = x_lim, ylim = y_lim,
                       caption = paste("padj <", padj_cutoff, "& |log2FC| >", lfc_cutoff,
                                       "—", nrow(clean), "tested"))
  ggsave(outfile, v, width = 12, height = 10, dpi = 300)
  invisible(v)
}

degs_for_heatmap <- function(res, padj_cutoff = 0.05, lfc_cutoff = 1, max_n = 400) {
  sig <- res[which(!is.na(res$padj) & res$padj < padj_cutoff &
                   abs(res$log2FoldChange) > lfc_cutoff), ]
  if (nrow(sig) == 0) return(character(0))
  sig <- sig[order(sig$padj), ]
  rownames(sig)[seq_len(min(nrow(sig), max_n))]
}

heatmap_for_comparison <- function(vsd, sig_genes, samples_keep, factor_name,
                                   conditions_levels, comparison_name, outfile) {
  if (length(sig_genes) == 0) { message("No DEGs for ", comparison_name); return(NULL) }
  mat <- assay(vsd)[sig_genes, samples_keep, drop = FALSE]
  mat_z <- t(scale(t(mat)))
  ann_df <- data.frame(
    Condition = factor(colData(vsd)[samples_keep, factor_name], levels = conditions_levels)
  )
  rownames(ann_df) <- samples_keep
  ord <- order(ann_df$Condition)
  mat_z <- mat_z[, ord, drop = FALSE]
  ann_df <- ann_df[ord, , drop = FALSE]
  ha <- HeatmapAnnotation(Condition = ann_df$Condition,
                          col = list(Condition = setNames(c("#2E86AB","#A23B72"),
                                                          conditions_levels)))
  col_fun <- circlize::colorRamp2(c(-2, 0, 2), c("blue", "white", "red"))
  ht <- Heatmap(mat_z, name = "Z-score", col = col_fun,
                top_annotation = ha,
                cluster_columns = FALSE,
                column_split = ann_df$Condition,
                show_row_names = FALSE,
                column_title = paste(comparison_name, "—", length(sig_genes), "DEGs"),
                use_raster = TRUE, raster_quality = 4)
  png(outfile, width = 900, height = 1300, res = 150)
  draw(ht); dev.off()
}
