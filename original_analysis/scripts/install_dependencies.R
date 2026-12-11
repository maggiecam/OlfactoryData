#!/usr/bin/env Rscript

# Install exactly the packages used by the analysis scripts. Run this once per
# R installation; the analysis itself never installs software implicitly.
cran_packages <- c("ggplot2", "pheatmap", "scales")
bioc_packages <- c(
  "DESeq2", "AnnotationDbi", "org.Hs.eg.db", "clusterProfiler", "enrichplot"
)

# Install only missing CRAN packages so existing compatible installations remain intact.
missing_cran <- cran_packages[!vapply(cran_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_cran)) install.packages(missing_cran, repos = "https://cloud.r-project.org")

# BiocManager selects the Bioconductor release compatible with the installed R.
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager", repos = "https://cloud.r-project.org")
}
missing_bioc <- bioc_packages[!vapply(bioc_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_bioc)) BiocManager::install(missing_bioc, ask = FALSE, update = FALSE)

message("Dependencies are available. Record sessionInfo() after a completed run.")
