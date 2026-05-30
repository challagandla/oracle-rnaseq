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
    library(tximport)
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
    library(pathview)
    library(yaml)
    library(optparse)
    library(here)
  })
}
