# GO / KEGG / GSEA helpers, multi-species.
# All accept a species_cfg list from get_species_config().

run_go <- function(gene_symbols, species_cfg, ont = "BP",
                   p = 0.05, q = 0.2, out_prefix = "GO") {
  if (length(gene_symbols) == 0) return(NULL)
  conv <- bitr(gene_symbols, fromType = "SYMBOL", toType = "ENTREZID",
               OrgDb = species_cfg$orgdb)
  if (nrow(conv) == 0) return(NULL)
  ego <- enrichGO(gene = conv$ENTREZID, OrgDb = species_cfg$orgdb,
                  ont = ont, pAdjustMethod = "BH",
                  pvalueCutoff = p, qvalueCutoff = q, readable = TRUE)
  if (is.null(ego) || nrow(ego@result) == 0) return(NULL)
  write.csv(as.data.frame(ego), paste0(out_prefix, "_GO_", ont, ".csv"), row.names = FALSE)
  p_dot <- dotplot(ego, showCategory = 20,
                   title = paste0("GO ", ont, " — ", basename(out_prefix))) +
    scale_y_discrete(labels = function(x)
      sapply(strwrap(x, width = 50, simplify = FALSE), paste, collapse = "\n"))
  ggsave(paste0(out_prefix, "_GO_", ont, "_dotplot.png"), p_dot, width = 14, height = 9, dpi = 200)
  ego
}

run_kegg <- function(gene_symbols, species_cfg, p = 0.05, q = 0.2, out_prefix = "KEGG") {
  if (length(gene_symbols) == 0) return(NULL)
  conv <- bitr(gene_symbols, fromType = "SYMBOL", toType = "ENTREZID",
               OrgDb = species_cfg$orgdb)
  if (nrow(conv) == 0) return(NULL)
  kk <- enrichKEGG(gene = conv$ENTREZID, organism = species_cfg$kegg_org,
                   pvalueCutoff = p, qvalueCutoff = q, pAdjustMethod = "BH")
  if (is.null(kk) || nrow(kk@result) == 0) return(NULL)
  write.csv(as.data.frame(kk), paste0(out_prefix, "_KEGG.csv"), row.names = FALSE)
  p_dot <- dotplot(kk, showCategory = 20,
                   title = paste0("KEGG — ", basename(out_prefix))) +
    scale_y_discrete(labels = function(x)
      sapply(strwrap(x, width = 50, simplify = FALSE), paste, collapse = "\n"))
  ggsave(paste0(out_prefix, "_KEGG_dotplot.png"), p_dot, width = 14, height = 9, dpi = 200)
  kk
}

run_gsea <- function(res, species_cfg, p = 0.05, out_prefix = "GSEA") {
  # Preranked GSEA on shrunken LFC, GO BP and KEGG.
  res2 <- res[!is.na(res$log2FoldChange), ]
  ranks <- res2$log2FoldChange; names(ranks) <- rownames(res2)
  conv <- bitr(names(ranks), fromType = "SYMBOL", toType = "ENTREZID",
               OrgDb = species_cfg$orgdb)
  rk <- ranks[conv$SYMBOL]; names(rk) <- conv$ENTREZID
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
