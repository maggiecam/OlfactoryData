#!/usr/bin/env Rscript
# Lesson: mosuite_workflow/lessons/04_batch_correction.md
# Optional only: Rscript mosuite_workflow/scripts/04_batch_correct_optional.R metadata.csv batch_column
# The CSV must contain exactly one row per primary-cohort sample, identified by
# sample_id, plus group and a documented technical batch column. It is never
# inferred from a PCA. Output is adjusted log-expression for visualization.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Provide a metadata CSV and a batch column; see lesson 04.")
meta <- read.csv(args[1], stringsAsFactors = FALSE, check.names = FALSE)
batch_col <- args[2]
if (!all(c("sample_id", "group", batch_col) %in% names(meta))) stop("Metadata lacks sample_id, group, or requested batch column.")
v <- readRDS("results/mosuite_workflow/normalized/primary_cohort/voom_expression_and_weights.rds")
if (anyDuplicated(meta$sample_id) || !setequal(meta$sample_id, colnames(v$E))) stop("Metadata must match the primary cohort exactly.")
meta <- meta[match(colnames(v$E), meta$sample_id), , drop = FALSE]
reference <- read.csv("results/mosuite_workflow/filtered/primary_cohort/sample_metadata.csv", check.names = FALSE)
reference <- reference[match(meta$sample_id, reference$sample_id), , drop = FALSE]
if (!identical(as.character(meta$group), as.character(reference$group))) stop("Group labels differ from the prepared metadata.")
if (anyNA(meta[[batch_col]]) || any(!nzchar(trimws(as.character(meta[[batch_col]])))) || anyNA(meta$group)) stop("Missing batch or group values.")
batch <- factor(meta[[batch_col]])
group <- factor(meta$group)
if (nlevels(batch) < 2 || any(table(batch) < 2)) stop("At least two batches, each with at least two samples, are required.")
if (!identical(sort(unique(as.character(group))), c("Control_IT", "NP"))) stop("Metadata groups must be Control_IT and NP.")
design <- model.matrix(~ batch + group)
if (qr(design)$rank < ncol(design)) stop("Batch and group are confounded; correction is not identifiable.")
# Preserve the biological group in ComBat's model. This output is not a raw
# count matrix and must never be given to DESeq2 as countData.
corrected <- sva::ComBat(dat = v$E, batch = batch, mod = model.matrix(~ group), par.prior = TRUE, prior.plots = FALSE)
out <- "results/mosuite_workflow/batch_corrected/primary_cohort"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
saveRDS(corrected, file.path(out, "combat_log_expression.rds"))
write.csv(meta, file.path(out, "batch_metadata.csv"), row.names = FALSE)
write.csv(as.data.frame.matrix(table(batch, group)), file.path(out, "batch_by_group.csv"))
for (stage in c("before_combat", "after_combat")) {
  mat <- if (stage == "before_combat") v$E else corrected
  var <- apply(mat, 1, stats::var)
  mat_pca <- mat[is.finite(var) & var > 0, , drop = FALSE]
  fit <- prcomp(t(mat_pca), scale. = TRUE, rank. = 2)
  pcvar <- 100 * fit$sdev[1:2]^2 / nrow(mat_pca)
  coords <- data.frame(sample_id = meta$sample_id, group = group, batch = batch, PC1 = fit$x[, 1], PC2 = fit$x[, 2])
  write.csv(coords, file.path(out, paste0(stage, "_pca_coordinates.csv")), row.names = FALSE)
  p <- ggplot2::ggplot(coords, ggplot2::aes(PC1, PC2, color = group, shape = batch)) + ggplot2::geom_point(size = 2) +
    ggplot2::labs(title = stage, subtitle = "PCA fitted separately at each stage", x = sprintf("PC1 (%.1f%%)", pcvar[1]), y = sprintf("PC2 (%.1f%%)", pcvar[2])) + ggplot2::theme_bw()
  ggplot2::ggsave(file.path(out, paste0(stage, "_pca.png")), p, width = 7, height = 5, dpi = 160)
  curves <- do.call(rbind, lapply(seq_len(ncol(mat)), function(i) {
    d <- density(mat[, i], n = 512)
    data.frame(x = d$x, density = d$y, sample_id = meta$sample_id[i], group = group[i])
  }))
  p <- ggplot2::ggplot(curves, ggplot2::aes(x, density, color = group, group = sample_id)) + ggplot2::geom_line(alpha = 0.45, linewidth = 0.35) +
    ggplot2::facet_wrap(~group) + ggplot2::labs(title = stage, subtitle = "One curve per sample", x = "Log-expression", y = "Density") + ggplot2::theme_bw()
  ggplot2::ggsave(file.path(out, paste0(stage, "_density.png")), p, width = 9, height = 5, dpi = 160)
}
writeLines(c(paste("Batch column:", batch_col), capture.output(sessionInfo())), file.path(out, "sessionInfo.txt"))
message("ComBat output saved; inspect before interpreting. This is not DESeq2 input.")
