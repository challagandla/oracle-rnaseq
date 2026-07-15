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
  conv$INPUT <- conv[[from_type]]
  conv
}

.mapping_summary <- function(path, input_ids, mapped, universe_ids = NULL, universe_mapped = NULL) {
  summary <- data.frame(
    input_ids = length(.normalise_ids(input_ids, strip_version = FALSE)),
    mapped_input_ids = if (is.null(mapped)) 0L else length(unique(mapped$INPUT)),
    universe_ids = if (is.null(universe_ids)) NA_integer_ else
      length(.normalise_ids(universe_ids, strip_version = FALSE)),
    mapped_universe_ids = if (is.null(universe_mapped)) NA_integer_ else
      length(unique(universe_mapped$INPUT))
  )
  write.csv(summary, path, row.names = FALSE)
}

run_go <- function(gene_ids, universe_ids, species_cfg, ont = "BP",
                   from_type = "ENSEMBL", strip_version = TRUE,
                   p = 0.05, q = 0.2, show_n = 20, out_prefix = "GO") {
  if (length(gene_ids) == 0) return(NULL)
  conv <- .map_to_entrez(gene_ids, species_cfg, from_type = from_type, strip_version = strip_version)
  universe <- .map_to_entrez(universe_ids, species_cfg, from_type = from_type,
                             strip_version = strip_version)
  .mapping_summary(paste0(out_prefix, "_GO_", ont, "_mapping.csv"),
                   gene_ids, conv, universe_ids, universe)
  if (is.null(conv) || nrow(conv) == 0 || is.null(universe) || nrow(universe) == 0) return(NULL)
  ego <- enrichGO(gene = unique(conv$ENTREZID), OrgDb = species_cfg$orgdb,
                  universe = unique(universe$ENTREZID),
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
    p_dot <- dotplot(ego, showCategory = show_n,
                     title = paste0("GO ", ont, " — ", basename(out_prefix))) +
      scale_y_discrete(labels = function(x)
        sapply(strwrap(x, width = 50, simplify = FALSE), paste, collapse = "\n"))
    ggsave(paste0(out_prefix, "_GO_", ont, "_dotplot.png"), p_dot, width = 14, height = 9, dpi = 200)
  }, error = function(e)
    message("GO ", ont, " dotplot for ", out_prefix, " skipped: ", conditionMessage(e)))
  ego
}

run_kegg <- function(gene_ids, universe_ids, species_cfg,
                     from_type = "ENSEMBL", strip_version = TRUE,
                     p = 0.05, q = 0.2, show_n = 20, out_prefix = "KEGG") {
  if (length(gene_ids) == 0) return(NULL)
  conv <- .map_to_entrez(gene_ids, species_cfg, from_type = from_type, strip_version = strip_version)
  universe <- .map_to_entrez(universe_ids, species_cfg, from_type = from_type,
                             strip_version = strip_version)
  .mapping_summary(paste0(out_prefix, "_KEGG_mapping.csv"),
                   gene_ids, conv, universe_ids, universe)
  if (is.null(conv) || nrow(conv) == 0 || is.null(universe) || nrow(universe) == 0) return(NULL)
  kk <- enrichKEGG(gene = unique(conv$ENTREZID), organism = species_cfg$kegg_org,
                   universe = unique(universe$ENTREZID),
                   pvalueCutoff = p, qvalueCutoff = q, pAdjustMethod = "BH")
  # Guard on the significant count (see run_go) to avoid an empty dotplot crash.
  kk_df <- as.data.frame(kk)
  if (is.null(kk) || nrow(kk_df) == 0) return(NULL)
  write.csv(kk_df, paste0(out_prefix, "_KEGG.csv"), row.names = FALSE)
  # Best-effort rendering (see run_go) — keep the CSV even if the plot fails.
  tryCatch({
    p_dot <- dotplot(kk, showCategory = show_n,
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
                     p = 0.05, rank_column = "stat", out_prefix = "GSEA") {
  if (!rank_column %in% colnames(res))
    stop("GSEA rank column is absent from DESeq2 results: ", rank_column)
  keep <- is.finite(res[[rank_column]])
  rank_df <- data.frame(INPUT = rownames(res)[keep], SCORE = res[[rank_column]][keep])
  if (toupper(from_type) == "ENSEMBL" && isTRUE(strip_version))
    rank_df$INPUT <- sub("\\..*$", "", rank_df$INPUT)
  rank_df <- rank_df[order(-abs(rank_df$SCORE), rank_df$INPUT), ]
  rank_df <- rank_df[!duplicated(rank_df$INPUT), ]

  conv <- .map_to_entrez(rank_df$INPUT, species_cfg,
                         from_type = from_type, strip_version = FALSE)
  .mapping_summary(paste0(out_prefix, "_GSEA_mapping.csv"), rank_df$INPUT, conv)
  if (is.null(conv) || nrow(conv) == 0) return(NULL)

  mapped <- merge(conv[, c("INPUT", "ENTREZID")], rank_df, by = "INPUT")
  mapped <- mapped[order(-abs(mapped$SCORE), mapped$ENTREZID), ]
  mapped <- mapped[!duplicated(mapped$ENTREZID), ]
  rk <- mapped$SCORE
  names(rk) <- mapped$ENTREZID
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
