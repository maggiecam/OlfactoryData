#!/usr/bin/env Rscript

# Matrix-based QC inspired by MOSuite's PCA and per-sample count-density
# plots (https://ccbr.github.io/MOSuite/reference/plot_pca.html and
# https://ccbr.github.io/MOSuite/reference/plot_histogram.html). This uses
# DESeq2 VST for PCA and log2(count + 0.5) for density; it does not require a
# MOSuite object or claim numerical equivalence to MOSuite's PCA defaults.
required <- c("DESeq2", "ggplot2", "scales")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Install missing packages: ", paste(missing, collapse = ", "))
suppressPackageStartupMessages({ library(DESeq2); library(ggplot2) })
dir.create("results/original_analysis/qc", recursive = TRUE, showWarnings = FALSE)
counts <- readRDS("data/derived/counts_ensembl.rds")
metadata <- read.csv("data/derived/sample_metadata.csv", check.names = FALSE)
if (anyDuplicated(metadata$sample_id) || !setequal(colnames(counts), metadata$sample_id)) {
  stop("Counts and sample metadata must contain the same unique sample IDs.")
}
metadata <- metadata[match(colnames(counts), metadata$sample_id), , drop = FALSE]
stopifnot(identical(colnames(counts), metadata$sample_id))

qc <- data.frame(sample_id = metadata$sample_id, group = metadata$group,
                 library_size = colSums(counts), detected_genes = colSums(counts > 0))
if (any(qc$library_size <= 0)) stop("A sample has zero assigned reads; inspect it before normalization.")
write.csv(qc, "results/original_analysis/qc/sample_qc_metrics_all_samples.csv", row.names = FALSE)

# Histograms show the distribution across samples; points identify individual
# samples without automatically flagging or removing outliers.
for (metric in c("library_size", "detected_genes")) {
  p <- ggplot(qc, aes(x = .data[[metric]], fill = group)) +
    geom_histogram(bins = 20, color = "white") + facet_wrap(~ group, scales = "free_y") +
    scale_x_continuous(labels = scales::label_number()) +
    labs(title = paste("Sample distribution:", gsub("_", " ", metric)), x = gsub("_", " ", metric), y = "Number of samples") +
    theme_bw() + theme(legend.position = "none")
  ggsave(paste0("results/original_analysis/qc/histogram_", metric, ".png"), p, width = 9, height = 4, dpi = 200)
}

# MOSuite calls this a histogram, but renders one density curve per sample.
# Compute curves separately to avoid reshaping the complete count matrix.
density_data <- do.call(rbind, lapply(seq_len(ncol(counts)), function(i) {
  d <- density(log2(counts[, i] + 0.5), n = 512)
  data.frame(x = d$x, density = d$y, sample_id = metadata$sample_id[i], group = metadata$group[i])
}))
p_density <- ggplot(density_data, aes(x, density, group = sample_id, color = group)) +
  geom_line(alpha = 0.45, linewidth = 0.35) + facet_wrap(~ group) +
  labs(title = "Per-sample raw count distributions", subtitle = "All genes; one density curve per sample",
       x = "log2(raw count + 0.5)", y = "Density") + theme_bw() + theme(legend.position = "none")
ggsave("results/original_analysis/qc/count_density_by_sample.png", p_density, width = 10, height = 5, dpi = 200)

make_pca <- function(selected, suffix, title) {
  mat <- counts[, selected, drop = FALSE]
  meta <- metadata[match(colnames(mat), metadata$sample_id), , drop = FALSE]
  # Same expression filter as the primary model, applied within each cohort.
  keep <- rowSums(mat >= 10L) >= 3L
  dds <- DESeqDataSetFromMatrix(mat[keep, , drop = FALSE],
                                 data.frame(group = meta$group, row.names = meta$sample_id), design = ~ 1)
  transformed <- vst(dds, blind = TRUE)
  pca <- plotPCA(transformed, intgroup = "group", returnData = TRUE)
  variance <- 100 * attr(pca, "percentVar")
  pca$sample_id <- rownames(pca)
  pca$group <- meta$group[match(pca$sample_id, meta$sample_id)]
  write.csv(pca[, c("sample_id", "group", "PC1", "PC2")],
            paste0("results/original_analysis/qc/pca_", suffix, "_coordinates.csv"), row.names = FALSE)
  p <- ggplot(pca, aes(PC1, PC2, color = group)) + geom_point(size = 2.5) +
    labs(title = title, subtitle = "Blind VST; 500 most variable retained genes",
         x = sprintf("PC1 (%.1f%%)", variance[1]), y = sprintf("PC2 (%.1f%%)", variance[2])) + theme_bw()
  ggsave(paste0("results/original_analysis/qc/pca_", suffix, ".png"), p, width = 7, height = 5, dpi = 200)
}
make_pca(metadata$sample_id, "all_samples", "PCA: all three groups")
make_pca(metadata$sample_id[metadata$group %in% c("NP", "Control_IT")],
         "primary_cohort", "PCA: primary comparison")
writeLines(capture.output(sessionInfo()), "results/original_analysis/qc/sessionInfo.txt")
message("Pre-model QC complete; inspect results/original_analysis/qc before interpreting the model.")
