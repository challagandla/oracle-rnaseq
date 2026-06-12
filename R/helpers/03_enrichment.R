# GO / KEGG / GSEA helpers, multi-species.
# All accept a species_cfg list from get_species_config().

.normalise_ids <- function(ids, from_type = "ENSEMBL", strip_version = TRUE) {
  ids <- unique(as.character(ids))
  ids <- ids[!is.na(ids) & nzchar(ids)]
  if (toupper(from_type) == "ENSEMBL" && isTRUE(strip_version)) {
    ids <- sub("\\..*$", "", ids)
  }
  ids
}

.map_to_entrez <- function(ids, species_cfg, from_type = "ENSEMBL", strip_version = TRUE) {
  from_type <- toupper(from_type)
  ids <- .normalise_ids(ids, from_type = from_type, strip_version = strip_version)
  if (length(ids) == 0) return(NULL)
  if (from_type == "ENTREZID") {
    return(data.frame(ENTREZID = ids, INPUT = ids, stringsAsFactors = FALSE))
  }
  conv <- tryCatch(
    bitr(ids, fromType = from_type, toType = "ENTREZID", OrgDb = species_cfg$orgdb),
    error = function(e) {
      message("ID mapping failed from ", from_type, " to ENTREZID: ", e$message)
      NULL
    }
  )
  if (is.null(conv) || nrow(conv) == 0) return(NULL)
  conv
}

run_go <- function(gene_ids, species_cfg, ont = "BP",
                   from_type = "ENSEMBL", strip_version = TRUE,
                   p = 0.05, q = 0.2, out_prefix = "GO") {
  if (length(gene_ids) == 0) return(NULL)
  conv <- .map_to_entrez(gene_ids, species_cfg, from_type = from_type, strip_version = strip_version)
  if (is.null(conv) || nrow(conv) == 0) return(NULL)
  ego <- enrichGO(gene = unique(conv$ENTREZID), OrgDb = species_cfg$orgdb,
                  ont = ont, pAdjustMethod = "BH",
                  pvalueCutoff = p, qvalueCutoff = q, readable = TRUE)
  # @result holds ALL tested terms; dotplot only renders significant ones.
  # Guard on the significant count (what as.data.frame returns) so an empty
  # plot doesn't crash ggplot's expand_limits ("replacement has length zero").
  ego_df <- as.data.frame(ego)
  if (is.null(ego) || nrow(ego_df) == 0) return(NULL)
  write.csv(ego_df, paste0(out_prefix, "_GO_", ont, ".csv"), row.names = FALSE)
  # Rendering is best-effort: the CSV (above) is the primary output. Some
  # enrichplot/ggplot2 combinations error in scale expansion on degenerate axes
  # ("replacement has length zero"); never let a plot failure lose the results.
  tryCatch({
    p_dot <- dotplot(ego, showCategory = 20,
                     title = paste0("GO ", ont, " — ", basename(out_prefix))) +
      scale_y_discrete(labels = function(x)
        sapply(strwrap(x, width = 50, simplify = FALSE), paste, collapse = "\n"))
    ggsave(paste0(out_prefix, "_GO_", ont, "_dotplot.png"), p_dot, width = 14, height = 9, dpi = 200)
  }, error = function(e)
    message("GO ", ont, " dotplot for ", out_prefix, " skipped: ", conditionMessage(e)))
  ego
}

run_kegg <- function(gene_ids, species_cfg,
                     from_type = "ENSEMBL", strip_version = TRUE,
                     p = 0.05, q = 0.2, out_prefix = "KEGG") {
  if (length(gene_ids) == 0) return(NULL)
  conv <- .map_to_entrez(gene_ids, species_cfg, from_type = from_type, strip_version = strip_version)
  if (is.null(conv) || nrow(conv) == 0) return(NULL)
  kk <- enrichKEGG(gene = unique(conv$ENTREZID), organism = species_cfg$kegg_org,
                   pvalueCutoff = p, qvalueCutoff = q, pAdjustMethod = "BH")
  # Guard on the significant count (see run_go) to avoid an empty dotplot crash.
  kk_df <- as.data.frame(kk)
  if (is.null(kk) || nrow(kk_df) == 0) return(NULL)
  write.csv(kk_df, paste0(out_prefix, "_KEGG.csv"), row.names = FALSE)
  # Best-effort rendering (see run_go) — keep the CSV even if the plot fails.
  tryCatch({
    p_dot <- dotplot(kk, showCategory = 20,
                     title = paste0("KEGG — ", basename(out_prefix))) +
      scale_y_discrete(labels = function(x)
        sapply(strwrap(x, width = 50, simplify = FALSE), paste, collapse = "\n"))
    ggsave(paste0(out_prefix, "_KEGG_dotplot.png"), p_dot, width = 14, height = 9, dpi = 200)
  }, error = function(e)
    message("KEGG dotplot for ", out_prefix, " skipped: ", conditionMessage(e)))
  kk
}

run_gsea <- function(res, species_cfg,
                     from_type = "ENSEMBL", strip_version = TRUE,
                     p = 0.05, out_prefix = "GSEA") {
  # Preranked GSEA on shrunken LFC, GO BP and KEGG.
  res2 <- res[!is.na(res$log2FoldChange), ]
  ranks <- res2$log2FoldChange
  input_ids <- rownames(res2)
  norm_ids <- .normalise_ids(input_ids, from_type = from_type, strip_version = strip_version)
  names(ranks) <- norm_ids

  conv <- .map_to_entrez(names(ranks), species_cfg, from_type = from_type, strip_version = FALSE)
  if (is.null(conv) || nrow(conv) == 0) return(NULL)

  key_col <- if (toupper(from_type) == "ENTREZID") "ENTREZID" else toupper(from_type)
  if (!key_col %in% colnames(conv)) {
    key_col <- colnames(conv)[1]
  }
  rk <- ranks[conv[[key_col]]]
  names(rk) <- conv$ENTREZID
  rk <- sort(na.omit(rk), decreasing = TRUE)
  rk <- rk[!duplicated(names(rk))]
  if (length(rk) < 50) return(NULL)

  go_gsea <- tryCatch(
    gseGO(geneList = rk, OrgDb = species_cfg$orgdb, ont = "BP",
          pvalueCutoff = p, verbose = FALSE),
    error = function(e) { message("gseGO failed: ", e$message); NULL })
  if (!is.null(go_gsea) && nrow(go_gsea@result))
    write.csv(as.data.frame(go_gsea), paste0(out_prefix, "_GSEA_GO_BP.csv"), row.names = FALSE)
  kegg_gsea <- tryCatch(
    gseKEGG(geneList = rk, organism = species_cfg$kegg_org,
            pvalueCutoff = p, verbose = FALSE),
    error = function(e) { message("gseKEGG failed: ", e$message); NULL })
  if (!is.null(kegg_gsea) && nrow(kegg_gsea@result))
    write.csv(as.data.frame(kegg_gsea), paste0(out_prefix, "_GSEA_KEGG.csv"), row.names = FALSE)
  list(go = go_gsea, kegg = kegg_gsea)
}
