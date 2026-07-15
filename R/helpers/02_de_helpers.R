# DE helper functions — contrast extraction, lfcShrink dispatch, volcano, heatmap.

extract_contrast <- function(dds, comp, shrink_method = "ashr") {
  allowed <- c("ashr", "apeglm", "normal")
  if (!shrink_method %in% allowed)
    stop("Unknown shrink method '", shrink_method, "'. Choose: ", paste(allowed, collapse = ", "))

  fac <- comp$factor
  num <- comp$numerator
  den <- comp$denominator
  coefficient <- comp$coefficient %||% NULL

  if (!is.null(coefficient)) {
    if (!coefficient %in% resultsNames(dds))
      stop("Unknown DESeq2 coefficient '", coefficient, "'. Available: ",
           paste(resultsNames(dds), collapse = ", "))
    raw <- results(dds, name = coefficient, independentFiltering = TRUE)
    shrunk <- lfcShrink(dds, coef = coefficient, res = raw, type = shrink_method)
    return(list(raw = raw, shrunk = shrunk, target = coefficient))
  }

  contrast <- c(fac, num, den)
  raw <- results(dds, contrast = contrast, independentFiltering = TRUE)
  if (shrink_method == "apeglm") {
    coefficient <- paste0(fac, "_", num, "_vs_", den)
    if (!coefficient %in% resultsNames(dds))
      stop("apeglm requires a coefficient. Expected '", coefficient,
           "' but it is unavailable. Use shrink_method: ashr or set comparison.coefficient ",
           "to one of: ", paste(resultsNames(dds), collapse = ", "))
    shrunk <- lfcShrink(dds, coef = coefficient, res = raw, type = shrink_method)
  } else {
    shrunk <- lfcShrink(dds, contrast = contrast, res = raw, type = shrink_method)
  }
  list(raw = raw, shrunk = shrunk, target = paste(contrast, collapse = ":"))
}

volcano_plot <- function(res, title, outfile,
                         padj_cutoff = 0.05, lfc_cutoff = 1) {
  clean <- res[!is.na(res$log2FoldChange) & !is.na(res$padj), ]
  if (nrow(clean) == 0) { message("No data for ", title); return(invisible(NULL)) }
  lfc_max <- max(abs(clean$log2FoldChange), na.rm = TRUE)
  if (!is.finite(lfc_max) || lfc_max <= 0) lfc_max <- 1
  x_lim   <- c(-lfc_max * 1.05, lfc_max * 1.05)
  positive_padj <- clean$padj[clean$padj > 0 & is.finite(clean$padj)]
  min_padj <- if (length(positive_padj)) min(positive_padj) else .Machine$double.xmin
  clean$padj[clean$padj <= 0] <- .Machine$double.xmin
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

select_degs <- function(res, padj_cutoff = 0.05, lfc_cutoff = 1) {
  sig <- res[which(!is.na(res$padj) & res$padj < padj_cutoff &
                   abs(res$log2FoldChange) > lfc_cutoff), ]
  if (nrow(sig) == 0) return(character(0))
  sig <- sig[order(sig$padj), ]
  rownames(sig)
}

degs_for_heatmap <- function(res, padj_cutoff = 0.05, lfc_cutoff = 1, max_n = 400) {
  head(select_degs(res, padj_cutoff = padj_cutoff, lfc_cutoff = lfc_cutoff), max_n)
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
