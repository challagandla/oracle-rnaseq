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
repo_root <- normalizePath(file.path(dirname(config_path), ".."), mustWork = TRUE)
helpers_dir <- file.path(repo_root, "R", "helpers")
species_yaml_path <- file.path(repo_root, "config", "species.yaml")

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
                       stringsAsFactors = FALSE)
stopifnot("sample_id" %in% colnames(metadata))
rownames(metadata) <- metadata$sample_id

# ---- Load counts ----
# Default: featureCounts gene-level table. If `de.use_salmon: true` in config
# AND --tx2gene is supplied AND Salmon quant directories exist, use tximport.
counts <- NULL
if (isTRUE(cfg$de$use_salmon) && !is.null(tx2gene_path) && file.exists(tx2gene_path)) {
  if (requireNamespace("tximport", quietly = TRUE)) {
    library(tximport)
    results_dir <- normalizePath(file.path(dirname(counts_path), ".."), mustWork = FALSE)
    salmon_dir <- file.path(results_dir, "salmon")
    quant_files <- file.path(salmon_dir, metadata$sample_id, "quant.sf")
    if (all(file.exists(quant_files))) {
      tx2gene <- read.table(tx2gene_path, header = FALSE, sep = "\t",
                            col.names = c("TXNAME", "GENEID"))
      txi <- tximport(quant_files, type = "salmon", tx2gene = tx2gene)
      counts <- round(txi$counts)
      colnames(counts) <- metadata$sample_id
      cat("Loaded counts from Salmon via tximport (", ncol(counts), "samples,",
          nrow(counts), "genes).\n")
    }
  }
}
if (is.null(counts)) {
  counts <- read.table(counts_path, header = TRUE, sep = "\t",
                       row.names = 1, check.names = FALSE)
  cat("Loaded counts from featureCounts table.\n")
}

# Reorder counts columns to match metadata rows; bail out if mismatched.
common <- intersect(colnames(counts), rownames(metadata))
if (length(common) < ncol(counts)) {
  missing <- setdiff(colnames(counts), rownames(metadata))
  warning("Samples in counts but not in metadata: ", paste(missing, collapse = ", "))
}
counts <- counts[, common, drop = FALSE]
metadata <- metadata[common, , drop = FALSE]
stopifnot(all(rownames(metadata) == colnames(counts)))

# ---- Convert design factors ----
de <- cfg$de
formula_obj <- as.formula(de$design_formula)
factor_vars <- all.vars(formula_obj)
for (v in factor_vars) {
  if (!v %in% colnames(metadata))
    stop("Design variable '", v, "' not a column in metadata.")
  metadata[[v]] <- as.factor(metadata[[v]])
}

# Set reference for primary factor (last term, mirrors DESeq2 convention)
primary_factor <- tail(factor_vars, 1)
if (!is.null(de$reference_level) && de$reference_level %in% levels(metadata[[primary_factor]])) {
  metadata[[primary_factor]] <- relevel(metadata[[primary_factor]], ref = de$reference_level)
  cat("Reference level for '", primary_factor, "': ", de$reference_level, "\n", sep = "")
}

# ---- DESeqDataSet ----
dds <- DESeqDataSetFromMatrix(countData = counts, colData = metadata, design = formula_obj)

# Pre-filter: keep genes with >= min_count in >= min_samples samples
min_count <- de$prefilter_min_count
ms <- de$prefilter_min_samples
if (identical(ms, "auto")) ms <- min(table(metadata[[primary_factor]]))
keep <- rowSums(counts(dds) >= min_count) >= ms
cat("Pre-filter: keeping", sum(keep), "/", length(keep), "genes",
    "(>=", min_count, "reads in >=", ms, "samples)\n")
dds <- dds[keep, ]

# ---- Run DESeq2 (also fits dispersion) ----
dds <- DESeq(dds)

# ---- Normalised counts + VST ----
write.csv(counts(dds, normalized = TRUE), "normalised_counts.csv")
vsd_qc  <- vst(dds, blind = isTRUE(de$vst_blind_qc))
vsd_viz <- vst(dds, blind = isTRUE(de$vst_blind_viz))

# ---- QC plots ----
plot_library_size(dds, ".")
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
    warning("Cook's-outlier samples (consider exclusion): ",
            paste(cook_info$flagged, collapse = ", "))
}

# ---- Optional sva (surrogate variable analysis) ----
# Best-effort: SVA augments the design with surrogate variables to absorb latent
# technical structure while protecting `condition`. It must never abort the run,
# so the whole block is guarded and falls back to the base design on any failure.
if (isTRUE(de$use_sva) && requireNamespace("sva", quietly = TRUE)) {
  sva_ok <- tryCatch({
    library(sva)
    dat <- counts(dds, normalized = TRUE) + 1
    mod  <- model.matrix(formula_obj, data = as.data.frame(colData(dds)))
    mod0 <- model.matrix(~ 1, data = as.data.frame(colData(dds)))
    # 'be' (Buja-Eyuboglu) is SVA's default and recommended estimator; 'leek'
    # over-estimates the SV count on small sample sizes (it proposed 12 SVs for
    # 18 samples here, saturating the model and breaking sva()).
    n.sv <- num.sv(dat, mod, method = "be")
    # Cap SVs so the augmented design stays estimable with residual df to spare:
    # n_samples - model_columns - n.sv must leave a buffer.
    max_sv <- max(0L, nrow(colData(dds)) - ncol(mod) - 2L)
    if (n.sv > max_sv) {
      message("SVA: capping surrogate variables from ", n.sv, " to ", max_sv,
              " to keep the design estimable.")
      n.sv <- max_sv
    }
    if (n.sv > 0) {
      svs <- sva(dat, mod, mod0, n.sv = n.sv)
      dds_sva <- dds
      for (i in seq_len(n.sv))
        colData(dds_sva)[[paste0("SV", i)]] <- svs$sv[, i]
      design(dds_sva) <- as.formula(paste("~",
        paste(c(paste0("SV", seq_len(n.sv)), all.vars(formula_obj)), collapse = " + ")))
      dds_sva <- DESeq(dds_sva)   # only commit below if this succeeds
      dds <- dds_sva
      cat("Added", n.sv, "surrogate variables to the design.\n")
    } else {
      cat("SVA: 0 surrogate variables estimated — keeping base design.\n")
    }
    TRUE
  }, error = function(e) {
    message("SVA failed (", conditionMessage(e),
            ") — proceeding with the base design (~ ", paste(all.vars(formula_obj), collapse = " + "), ").")
    FALSE
  })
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
  res <- extract_contrast(dds, comp, shrink_method = shr)
  write.csv(as.data.frame(res), paste0("DE_", cn, ".csv"))
  sig <- degs_for_heatmap(res,
                          padj_cutoff = de$padj_cutoff,
                          lfc_cutoff  = de$lfc_cutoff, max_n = 400)
  all_sig[[cn]] <- sig
  cat("DEGs:", length(sig),
      "  (padj <", de$padj_cutoff, "& |log2FC| >", de$lfc_cutoff, ")\n")

  volcano_plot(res, title = cn, outfile = paste0("Volcano_", cn, ".png"),
               padj_cutoff = de$padj_cutoff, lfc_cutoff = de$lfc_cutoff)
  plot_ma(res, paste0("MA_", cn, ".png"), padj_cutoff = de$padj_cutoff)
  plot_pvalue_histogram(res, paste0("Phist_", cn, ".png"))

  samples_keep <- rownames(metadata)[metadata[[comp$factor]] %in% c(comp$numerator, comp$denominator)]
  heatmap_for_comparison(vsd_viz, sig, samples_keep,
                         factor_name = comp$factor,
                         conditions_levels = c(comp$denominator, comp$numerator),
                         comparison_name = cn,
                         outfile = paste0("Heatmap_", cn, ".png"))

  # Enrichment: map the actual count-table identifiers using cfg$enrichment$gene_id_type.
  go_ontologies <- enrichment_cfg$go_ontology %||% "BP"
  go_results <- list()
  for (ont in go_ontologies) {
    go_results[[ont]] <- run_go(sig, species_cfg, ont = ont,
                                from_type = id_type, strip_version = strip_versions,
                                p = enrichment_cfg$go_pvalue, q = enrichment_cfg$go_qvalue,
                                out_prefix = cn)
  }
  kk  <- run_kegg(sig, species_cfg,
                  from_type = id_type, strip_version = strip_versions,
                  p = enrichment_cfg$kegg_pvalue, q = enrichment_cfg$kegg_qvalue,
                  out_prefix = cn)
  gs  <- run_gsea(res, species_cfg,
                  from_type = id_type, strip_version = strip_versions,
                  p = enrichment_cfg$gsea_pvalue, out_prefix = cn)

  up_set   <- rownames(res)[which(!is.na(res$padj) & res$padj < de$padj_cutoff &
                                  res$log2FoldChange >  de$lfc_cutoff)]
  down_set <- rownames(res)[which(!is.na(res$padj) & res$padj < de$padj_cutoff &
                                  res$log2FoldChange < -de$lfc_cutoff)]
  if (isTRUE(enrichment_cfg$run_up_down_separately)) {
    for (ont in go_ontologies) {
      run_go(up_set,   species_cfg, ont = ont, from_type = id_type,
             strip_version = strip_versions, out_prefix = paste0(cn, "_up"))
      run_go(down_set, species_cfg, ont = ont, from_type = id_type,
             strip_version = strip_versions, out_prefix = paste0(cn, "_down"))
    }
    run_kegg(up_set,   species_cfg, from_type = id_type,
             strip_version = strip_versions, out_prefix = paste0(cn, "_up"))
    run_kegg(down_set, species_cfg, from_type = id_type,
             strip_version = strip_versions, out_prefix = paste0(cn, "_down"))
  }

  go_total <- sum(sapply(go_results, function(g) if (is.null(g)) 0L else nrow(g@result)))
  gsea_go_n   <- if (!is.null(gs) && !is.null(gs$go)   && nrow(gs$go@result)   > 0) nrow(gs$go@result)   else 0L
  gsea_kegg_n <- if (!is.null(gs) && !is.null(gs$kegg) && nrow(gs$kegg@result) > 0) nrow(gs$kegg@result) else 0L
  summary_rows[[cn]] <- data.frame(
    comparison   = cn,
    DEGs_total   = length(sig),
    DEGs_up      = length(up_set),
    DEGs_down    = length(down_set),
    GO_terms     = go_total,
    KEGG_paths   = ifelse(is.null(kk), 0, nrow(kk@result)),
    GSEA_GO_sets = gsea_go_n,
    GSEA_KEGG    = gsea_kegg_n
  )
}

# ---- Multi-comparison overlap (only if >= 2 comparisons) ----
if (length(all_sig) >= 2) {
  if (requireNamespace("eulerr", quietly = TRUE)) {
    fit <- eulerr::euler(all_sig)
    png("Overlap_DEGs.png", width = 1200, height = 1000, res = 200)
    print(plot(fit, quantities = TRUE, fills = c("#2E86AB", "#A23B72", "#6A994E", "#F18F01")))
    dev.off()
  }
}

# ---- Summary + sessionInfo ----
sum_df <- do.call(rbind, summary_rows)
write.csv(sum_df, "analysis_summary.csv", row.names = FALSE)
cat("\nWriting sessionInfo for reproducibility.\n")
capture.output(sessionInfo(), file = "sessionInfo.txt")
cat("All comparisons complete. Outputs in:", getwd(), "\n")
