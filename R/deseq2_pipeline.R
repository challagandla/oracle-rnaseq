###############################################################################
# ORACLE RNA-seq — DESeq2 + GO/KEGG/GSEA pipeline (metadata-driven)
# Invoked by Snakemake rule run_deseq2 with --counts --metadata --tx2gene
# --config --outdir. All experimental design (formula, batch column, reference
# level, comparisons) comes from config/config.yaml. Nothing is hardcoded.
###############################################################################

# ---- CLI parsing ----
suppressPackageStartupMessages({
  library(optparse)
  library(yaml)
})
opt_list <- list(
  make_option("--counts",   type = "character", help = "genes-x-samples TSV (Geneid index)"),
  make_option("--metadata", type = "character", help = "samples TSV"),
  make_option("--tx2gene",  type = "character", default = NULL,
              help = "transcript→gene mapping (optional, for Salmon/tximport)"),
  make_option("--config",   type = "character", help = "config.yaml"),
  make_option("--species-config", type = "character", help = "species.yaml"),
  make_option("--outdir",   type = "character", help = "output directory")
)
opt <- parse_args(OptionParser(option_list = opt_list))

# Resolve every important path BEFORE setwd(). This avoids helper/config lookup
# failures when Snakemake passes relative paths and the script changes into
# results/r_outputs.
config_path <- normalizePath(opt$config, mustWork = TRUE)
counts_path <- normalizePath(opt$counts, mustWork = TRUE)
metadata_path <- normalizePath(opt$metadata, mustWork = TRUE)
tx2gene_path <- if (!is.null(opt$tx2gene)) normalizePath(opt$tx2gene, mustWork = FALSE) else NULL
species_yaml_path <- normalizePath(opt$`species-config`, mustWork = TRUE)
script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (length(script_arg) != 1) stop("Could not determine the R script path.")
script_path <- normalizePath(sub("^--file=", "", script_arg), mustWork = TRUE)
helpers_dir <- file.path(dirname(script_path), "helpers")

cfg <- yaml::read_yaml(config_path)
dir.create(opt$outdir, recursive = TRUE, showWarnings = FALSE)
setwd(opt$outdir)
set.seed(1)

# ---- Helpers ----
source(file.path(helpers_dir, "00_pkg_mgmt.R"))
source(file.path(helpers_dir, "01_qc_plots.R"))
source(file.path(helpers_dir, "02_de_helpers.R"))
source(file.path(helpers_dir, "03_enrichment.R"))
source(file.path(helpers_dir, "04_species_config.R"))
load_pkgs()

# ---- Species ----
species_cfg <- get_species_config(
  species_yaml_path = species_yaml_path,
  species_key = cfg$species
)
cat("Species:", species_cfg$species, " | OrgDb:", species_cfg$orgdb_name,
    " | KEGG:", species_cfg$kegg_org, "\n")

# ---- Load metadata ----
metadata <- read.table(metadata_path, header = TRUE, sep = "\t", check.names = FALSE,
                       stringsAsFactors = FALSE, na.strings = c("NA"))
if (!"sample_id" %in% colnames(metadata)) stop("metadata is missing sample_id.")
if (anyNA(metadata$sample_id) || any(!nzchar(trimws(metadata$sample_id))))
  stop("metadata contains an empty sample_id.")
if (anyDuplicated(metadata$sample_id))
  stop("metadata contains duplicate sample_id values: ",
       paste(unique(metadata$sample_id[duplicated(metadata$sample_id)]), collapse = ", "))
rownames(metadata) <- metadata$sample_id

# ---- Convert design factors ----
de <- cfg$de
if (is.null(de$comparisons) || length(de$comparisons) == 0)
  stop("de.comparisons must contain at least one comparison.")
formula_obj <- as.formula(de$design_formula)
factor_vars <- all.vars(formula_obj)
primary_factor <- de$primary_factor %||% NULL
if (is.null(primary_factor) || !primary_factor %in% factor_vars)
  stop("de.primary_factor must name a variable in de.design_formula.")
continuous_vars <- unlist(de$continuous_covariates %||% character(), use.names = FALSE)
unknown_continuous <- setdiff(continuous_vars, factor_vars)
if (length(unknown_continuous))
  stop("Continuous covariates are absent from the design formula: ",
       paste(unknown_continuous, collapse = ", "))
for (v in factor_vars) {
  if (!v %in% colnames(metadata))
    stop("Design variable '", v, "' not a column in metadata.")
  if (anyNA(metadata[[v]]) || any(!nzchar(trimws(as.character(metadata[[v]])))))
    stop("Design variable '", v, "' contains missing values.")
  if (v %in% continuous_vars) {
    converted <- suppressWarnings(as.numeric(metadata[[v]]))
    if (anyNA(converted)) stop("Continuous covariate '", v, "' is not fully numeric.")
    metadata[[v]] <- converted
  } else {
    metadata[[v]] <- droplevels(as.factor(metadata[[v]]))
  }
}
if (primary_factor %in% continuous_vars)
  stop("de.primary_factor must be categorical, not a continuous covariate.")

# Set and validate the reference for the declared biological factor.
if (!is.null(de$reference_level)) {
  if (!de$reference_level %in% levels(metadata[[primary_factor]]))
    stop("Reference level '", de$reference_level, "' is absent from '", primary_factor, "'.")
  metadata[[primary_factor]] <- relevel(metadata[[primary_factor]], ref = de$reference_level)
  cat("Reference level for '", primary_factor, "': ", de$reference_level, "\n", sep = "")
}

# Validate comparison columns/levels before fitting an expensive model.
comparison_names <- character()
for (comp in de$comparisons) {
  comp$factor <- comp$factor %||% primary_factor
  if (is.null(comp$name) || !grepl("^[A-Za-z0-9_.-]+$", comp$name))
    stop("Every comparison needs a filesystem-safe name.")
  if (comp$name %in% comparison_names) stop("Duplicate comparison name: ", comp$name)
  comparison_names <- c(comparison_names, comp$name)
  if (!comp$factor %in% factor_vars || comp$factor %in% continuous_vars)
    stop("Comparison '", comp$name, "' factor must be a categorical design variable: ", comp$factor)
  for (level in c(comp$numerator, comp$denominator)) {
    if (is.null(level) || !level %in% levels(metadata[[comp$factor]]))
      stop("Comparison '", comp$name, "' requests an absent level in '", comp$factor, "'.")
    if (sum(metadata[[comp$factor]] == level) < 2)
      stop("Comparison '", comp$name, "' level '", level, "' has fewer than 2 samples.")
  }
}

base_model_matrix <- model.matrix(formula_obj, data = metadata)
if (qr(base_model_matrix)$rank < ncol(base_model_matrix))
  stop("The design matrix is not full rank. Check confounding and redundant variables.")
if (nrow(base_model_matrix) <= ncol(base_model_matrix))
  stop("The design has no residual degrees of freedom; add replicates or simplify the model.")

# ---- Load counts and construct the correct DESeq2 object ----
txi <- NULL
if (isTRUE(de$use_salmon)) {
  if (!requireNamespace("tximport", quietly = TRUE))
    stop("de.use_salmon is true but tximport is unavailable.")
  if (is.null(tx2gene_path) || !file.exists(tx2gene_path))
    stop("de.use_salmon is true but tx2gene is missing.")
  results_dir <- normalizePath(file.path(dirname(counts_path), ".."), mustWork = TRUE)
  quant_files <- file.path(results_dir, "salmon", metadata$sample_id, "quant.sf")
  names(quant_files) <- metadata$sample_id
  missing_quant <- quant_files[!file.exists(quant_files)]
  if (length(missing_quant))
    stop("de.use_salmon is true but quant.sf is missing for: ",
         paste(names(missing_quant), collapse = ", "))
  tx2gene <- read.table(tx2gene_path, header = FALSE, sep = "\t",
                        col.names = c("TXNAME", "GENEID"), stringsAsFactors = FALSE)
  if (anyDuplicated(tx2gene$TXNAME)) stop("tx2gene contains duplicate transcript IDs.")
  txi <- tximport::tximport(quant_files, type = "salmon", tx2gene = tx2gene)
  dds <- DESeqDataSetFromTximport(txi, colData = metadata, design = formula_obj)
  count_source <- "Salmon via tximport; DESeqDataSetFromTximport length offsets retained"
  cat("Loaded Salmon estimates via tximport (", ncol(dds), " samples, ",
      nrow(dds), " genes).\n", sep = "")
} else {
  count_matrix <- read.table(counts_path, header = TRUE, sep = "\t",
                             row.names = 1, check.names = FALSE)
  if (anyDuplicated(rownames(count_matrix))) stop("count table contains duplicate gene IDs.")
  missing_in_metadata <- setdiff(colnames(count_matrix), rownames(metadata))
  missing_in_counts <- setdiff(rownames(metadata), colnames(count_matrix))
  if (length(missing_in_metadata) || length(missing_in_counts))
    stop("Count/metadata sample mismatch. Counts-only: ",
         paste(missing_in_metadata, collapse = ", "), "; metadata-only: ",
         paste(missing_in_counts, collapse = ", "))
  count_matrix <- as.matrix(count_matrix[, rownames(metadata), drop = FALSE])
  storage.mode(count_matrix) <- "numeric"
  if (anyNA(count_matrix) || any(!is.finite(count_matrix)) || any(count_matrix < 0) ||
      any(abs(count_matrix - round(count_matrix)) > 1e-8))
    stop("featureCounts matrix must contain finite, non-negative integer counts.")
  dds <- DESeqDataSetFromMatrix(countData = round(count_matrix),
                                colData = metadata, design = formula_obj)
  count_source <- "featureCounts integer gene counts"
  cat("Loaded counts from featureCounts table.\n")
}

# Pre-filter: keep genes with >= min_count in >= min_samples samples
min_count <- de$prefilter_min_count
ms <- de$prefilter_min_samples
if (identical(ms, "auto")) ms <- min(table(metadata[[primary_factor]]))
keep <- rowSums(counts(dds) >= min_count) >= ms
cat("Pre-filter: keeping", sum(keep), "/", length(keep), "genes",
    "(>=", min_count, "reads in >=", ms, "samples)\n")
dds <- dds[keep, ]
if (nrow(dds) < 2) stop("Fewer than two genes remain after prefiltering.")

# ---- Run DESeq2 (also fits dispersion) ----
dds <- DESeq(dds)

# ---- Optional surrogate-variable analysis ----
# This path is fail-closed: if requested, the requested adjustment must succeed.
if (isTRUE(de$use_sva)) {
  if (!requireNamespace("sva", quietly = TRUE))
    stop("de.use_sva is true but the sva package is unavailable.")
  mod <- model.matrix(formula_obj, data = as.data.frame(colData(dds)))
  term_factors <- attr(terms(formula_obj), "factors")
  nuisance_terms <- if (primary_factor %in% rownames(term_factors)) {
    colnames(term_factors)[term_factors[primary_factor, ] == 0]
  } else character()
  null_formula <- if (length(nuisance_terms)) reformulate(nuisance_terms) else ~ 1
  mod0 <- model.matrix(null_formula, data = as.data.frame(colData(dds)))
  transformed <- log2(counts(dds, normalized = TRUE) + 1)
  n.sv <- sva::num.sv(transformed, mod, method = "be")
  max_sv <- max(0L, nrow(colData(dds)) - ncol(mod) - 2L)
  n.sv <- min(n.sv, max_sv)
  if (n.sv > 0) {
    svs <- sva::svaseq(as.matrix(counts(dds)), mod, mod0, n.sv = n.sv)$sv
    for (i in seq_len(n.sv)) colData(dds)[[paste0("SV", i)]] <- svs[, i]
    rhs <- paste(deparse(formula_obj[[2]]), collapse = "")
    design(dds) <- as.formula(paste("~", paste0("SV", seq_len(n.sv), collapse = " + "),
                                    "+", rhs))
    augmented <- model.matrix(design(dds), data = as.data.frame(colData(dds)))
    if (qr(augmented)$rank < ncol(augmented) || nrow(augmented) <= ncol(augmented))
      stop("The SVA-augmented design is not estimable.")
    write.table(data.frame(sample_id = colnames(dds), svs, check.names = FALSE),
                "surrogate_variables.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
    dds <- DESeq(dds)
    cat("Added", n.sv, "surrogate variables while preserving the original formula.\n")
  } else {
    cat("SVA estimated zero surrogate variables; the base design is retained.\n")
  }
}

# ---- Normalised counts + VST ----
write.csv(counts(dds, normalized = TRUE), "normalised_counts.csv")
if (nrow(dds) < 1000) {
  vsd_qc <- varianceStabilizingTransformation(dds, blind = isTRUE(de$vst_blind_qc))
  vsd_viz <- varianceStabilizingTransformation(dds, blind = isTRUE(de$vst_blind_viz))
} else {
  vsd_qc <- vst(dds, blind = isTRUE(de$vst_blind_qc))
  vsd_viz <- vst(dds, blind = isTRUE(de$vst_blind_viz))
}

# ---- Model and input provenance ----
final_design_matrix <- model.matrix(design(dds), data = as.data.frame(colData(dds)))
write.table(final_design_matrix, "design_matrix.tsv", sep = "\t", quote = FALSE)
write.table(as.data.frame(colData(dds)), "metadata_used.tsv", sep = "\t",
            quote = FALSE, row.names = FALSE)
writeLines(resultsNames(dds), "results_names.txt")
writeLines(count_source, "count_source.txt")

# ---- QC plots ----
plot_library_size(dds, ".", group = primary_factor)
plot_pca_by(vsd_qc, intgroup = primary_factor,
            title = "PCA (blind VST) — coloured by primary factor",
            outfile = "QC_PCA_condition.png")
if (!is.null(de$batch_column) && de$batch_column %in% colnames(metadata)) {
  metadata[[de$batch_column]] <- as.factor(metadata[[de$batch_column]])
  plot_pca_by(vsd_qc, intgroup = c(de$batch_column, primary_factor),
              title = paste("PCA — coloured by", de$batch_column, "/ shape by", primary_factor),
              outfile = paste0("QC_PCA_by_", de$batch_column, ".png"))
}
plot_sample_distance(vsd_qc, "QC_sample_distance.png")
plot_dispersion(dds, "QC_dispersion.png")
plot_cooks_boxplot(dds, "QC_cooks.png")

# Flag outlier samples by max Cook's distance (3× median rule of thumb)
cook_info <- flag_cooks_outliers(dds)
if (!is.null(cook_info)) {
  write.csv(data.frame(sample = names(cook_info$per_sample_max),
                       max_cooks = cook_info$per_sample_max,
                       flagged   = names(cook_info$per_sample_max) %in% cook_info$flagged),
            "QC_cooks_per_sample.csv", row.names = FALSE)
  if (length(cook_info$flagged))
    warning("Samples with unusually large maximum Cook's distance require review with ",
            "MultiQC/PCA and design context; do not exclude automatically: ",
            paste(cook_info$flagged, collapse = ", "))
}

# ---- Enrichment ID configuration ----
enrichment_cfg <- cfg$enrichment
id_type <- enrichment_cfg$gene_id_type %||% "ENSEMBL"
strip_versions <- isTRUE(enrichment_cfg$strip_ensembl_version)

# ---- Iterate comparisons ----
shr <- de$shrink_method %||% "ashr"
all_sig <- list()
summary_rows <- list()

for (comp in de$comparisons) {
  if (is.null(comp$factor)) comp$factor <- primary_factor
  cn <- comp$name
  cat("\n=== Comparison:", cn, "===\n")
  contrast_result <- extract_contrast(dds, comp, shrink_method = shr)
  raw_res <- contrast_result$raw
  res <- contrast_result$shrunk
  res_df <- as.data.frame(res)
  res_df <- cbind(gene_id = rownames(res_df), res_df)
  write.csv(res_df, paste0("DE_", cn, ".csv"), row.names = FALSE)

  sig_all <- select_degs(res,
                         padj_cutoff = de$padj_cutoff,
                         lfc_cutoff  = de$lfc_cutoff)
  heatmap_genes <- head(sig_all, 400)
  tested_universe <- rownames(raw_res)[is.finite(raw_res$pvalue)]
  all_sig[[cn]] <- sig_all
  cat("DEGs:", length(sig_all),
      "  (padj <", de$padj_cutoff, "& |log2FC| >", de$lfc_cutoff, ")\n")

  volcano_plot(res, title = cn, outfile = paste0("Volcano_", cn, ".png"),
               padj_cutoff = de$pvalue_cutoff_volcano %||% de$padj_cutoff,
               lfc_cutoff = de$lfc_cutoff)
  plot_ma(res, paste0("MA_", cn, ".png"), padj_cutoff = de$padj_cutoff)
  plot_pvalue_histogram(raw_res, paste0("Phist_", cn, ".png"))

  samples_keep <- rownames(metadata)[metadata[[comp$factor]] %in% c(comp$numerator, comp$denominator)]
  heatmap_for_comparison(vsd_viz, heatmap_genes, samples_keep,
                         factor_name = comp$factor,
                         conditions_levels = c(comp$denominator, comp$numerator),
                         comparison_name = cn,
                         outfile = paste0("Heatmap_", cn, ".png"))

  # Enrichment: map the actual count-table identifiers using cfg$enrichment$gene_id_type.
  go_ontologies <- enrichment_cfg$go_ontology %||% "BP"
  show_n <- enrichment_cfg$show_n_terms %||% 20
  go_results <- list()
  for (ont in go_ontologies) {
    go_results[ont] <- list(run_go(sig_all, tested_universe, species_cfg, ont = ont,
                                   from_type = id_type, strip_version = strip_versions,
                                   p = enrichment_cfg$go_pvalue, q = enrichment_cfg$go_qvalue,
                                   show_n = show_n, out_prefix = cn))
  }
  kk  <- run_kegg(sig_all, tested_universe, species_cfg,
                  from_type = id_type, strip_version = strip_versions,
                  p = enrichment_cfg$kegg_pvalue, q = enrichment_cfg$kegg_qvalue,
                  show_n = show_n, out_prefix = cn)
  gs  <- run_gsea(raw_res, species_cfg,
                  from_type = id_type, strip_version = strip_versions,
                  p = enrichment_cfg$gsea_pvalue,
                  rank_column = enrichment_cfg$gsea_rank %||% "stat",
                  out_prefix = cn)

  up_set   <- rownames(res)[which(!is.na(res$padj) & res$padj < de$padj_cutoff &
                                  res$log2FoldChange >  de$lfc_cutoff)]
  down_set <- rownames(res)[which(!is.na(res$padj) & res$padj < de$padj_cutoff &
                                  res$log2FoldChange < -de$lfc_cutoff)]
  if (isTRUE(enrichment_cfg$run_up_down_separately)) {
    for (ont in go_ontologies) {
      run_go(up_set, tested_universe, species_cfg, ont = ont, from_type = id_type,
             strip_version = strip_versions, p = enrichment_cfg$go_pvalue,
             q = enrichment_cfg$go_qvalue, show_n = show_n,
             out_prefix = paste0(cn, "_up"))
      run_go(down_set, tested_universe, species_cfg, ont = ont, from_type = id_type,
             strip_version = strip_versions, p = enrichment_cfg$go_pvalue,
             q = enrichment_cfg$go_qvalue, show_n = show_n,
             out_prefix = paste0(cn, "_down"))
    }
    run_kegg(up_set, tested_universe, species_cfg, from_type = id_type,
             strip_version = strip_versions, p = enrichment_cfg$kegg_pvalue,
             q = enrichment_cfg$kegg_qvalue, show_n = show_n,
             out_prefix = paste0(cn, "_up"))
    run_kegg(down_set, tested_universe, species_cfg, from_type = id_type,
             strip_version = strip_versions, p = enrichment_cfg$kegg_pvalue,
             q = enrichment_cfg$kegg_qvalue, show_n = show_n,
             out_prefix = paste0(cn, "_down"))
  }

  go_total <- sum(vapply(go_results,
                         function(g) if (is.null(g)) 0L else nrow(as.data.frame(g)),
                         integer(1)))
  gsea_go_n <- if (!is.null(gs) && !is.null(gs$go)) nrow(as.data.frame(gs$go)) else 0L
  gsea_kegg_n <- if (!is.null(gs) && !is.null(gs$kegg)) nrow(as.data.frame(gs$kegg)) else 0L
  summary_rows[[cn]] <- data.frame(
    comparison   = cn,
    contrast     = contrast_result$target,
    count_source = count_source,
    tested_genes = length(tested_universe),
    DEGs_total   = length(sig_all),
    DEGs_up      = length(up_set),
    DEGs_down    = length(down_set),
    GO_terms     = go_total,
    KEGG_paths   = if (is.null(kk)) 0L else nrow(as.data.frame(kk)),
    GSEA_GO_sets = gsea_go_n,
    GSEA_KEGG    = gsea_kegg_n
  )
}

# ---- Multi-comparison overlap (only if >= 2 comparisons) ----
if (length(all_sig) >= 2) {
  if (requireNamespace("eulerr", quietly = TRUE)) {
    tryCatch({
      fit <- eulerr::euler(all_sig)
      png("Overlap_DEGs.png", width = 1200, height = 1000, res = 200)
      print(plot(fit, quantities = TRUE))
      dev.off()
    }, error = function(e) message("DEG overlap plot skipped: ", conditionMessage(e)))
  }
}

# ---- Summary + sessionInfo ----
sum_df <- do.call(rbind, summary_rows)
write.csv(sum_df, "analysis_summary.csv", row.names = FALSE)
cat("\nWriting sessionInfo for reproducibility.\n")
capture.output(sessionInfo(), file = "sessionInfo.txt")
cat("All comparisons complete. Outputs in:", getwd(), "\n")
