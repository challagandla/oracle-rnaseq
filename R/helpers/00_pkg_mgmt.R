# Package management — uses conda-installed packages if available, otherwise
# falls back to BiocManager / install.packages. Loads with suppressed startup.
ensure_pkg <- function(pkg, bioc = FALSE) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    if (bioc) {
      if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
      BiocManager::install(pkg, ask = FALSE, update = FALSE)
    } else {
      install.packages(pkg, repos = "https://cloud.r-project.org")
    }
  }
}

load_pkgs <- function() {
  suppressPackageStartupMessages({
    library(DESeq2)
    library(ggplot2)
    library(ggrepel)
    library(RColorBrewer)
    library(cowplot)
    library(ComplexHeatmap)
    library(circlize)
    library(fgsea)
    library(dplyr)
    library(tidyr)
    library(tibble)
    library(EnhancedVolcano)
    library(AnnotationDbi)
    library(pheatmap)
    library(eulerr)
    library(clusterProfiler)
    library(yaml)
    library(optparse)
    # tximport is only needed for the Salmon/tximport path (de.use_salmon); it is
    # loaded on demand in deseq2_pipeline.R. pathview is not used by any helper.
    # Load both only if present so a featureCounts-only run does not require them.
    if (requireNamespace("tximport", quietly = TRUE)) library(tximport)
    if (requireNamespace("pathview", quietly = TRUE)) library(pathview)
  })
}
