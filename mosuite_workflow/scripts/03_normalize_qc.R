#!/usr/bin/env Rscript
# Lesson: mosuite_workflow/lessons/03_normalize_qc.md
# Input: raw filtered counts and matching metadata for each cohort. Output:
# TMM factors, voom expression, PCA coordinates, and before/after density plots.
# Run: Rscript mosuite_workflow/scripts/03_normalize_qc.R
library(ggplot2)
for (cohort in c("all_samples", "primary_cohort")) {
  input <- file.path("results/mosuite_workflow/filtered", cohort)
  out <- file.path("results/mosuite_workflow/normalized", cohort)
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  raw <- readRDS(file.path(input, "filtered_raw_counts.rds"))
  meta <- read.csv(file.path(input, "sample_metadata.csv"), check.names = FALSE)
  full <- readRDS("results/mosuite_workflow/clean/clean_counts.rds")
  stopifnot(identical(colnames(raw), meta$sample_id))
  # Keep full-library sizes, so CPM and effective library sizes reflect all
  # assigned genes even though TMM is estimated from the retained genes.
  y <- edgeR::DGEList(counts = raw, lib.size = colSums(full[, meta$sample_id, drop = FALSE]))
  before <- log2(edgeR::cpm(y, log = FALSE) + 0.5)
  y <- edgeR::calcNormFactors(y, method = "TMM")
  # norm.factors affect effective library sizes. normalize.method = none avoids
  # applying the MOSuite wrapper's default quantile normalization on top.
  v <- limma::voom(y, normalize.method = "none", plot = FALSE)
  after <- v$E
  saveRDS(v, file.path(out, "voom_expression_and_weights.rds"))
  write.csv(data.frame(sample_id = meta$sample_id, group = meta$group,
                       library_size = y$samples$lib.size, tmm_factor = y$samples$norm.factors,
                       effective_library_size = y$samples$lib.size * y$samples$norm.factors),
            file.path(out, "tmm_factors.csv"), row.names = FALSE)
  for (stage in c("before_tmm", "after_tmm_voom")) {
    mat <- if (stage == "before_tmm") before else after
    # MOSuite calc_pca uses samples as rows, excludes zero-variance genes,
    # and centers and scales each gene. We use the same PCA procedure on the
    # explicitly labeled log-expression input; the inputs are deliberate.
    variances <- apply(mat, 1, stats::var)
    mat_pca <- mat[is.finite(variances) & variances > 0, , drop = FALSE]
    fit <- prcomp(t(mat_pca), center = TRUE, scale. = TRUE, rank. = 2)
    # Total variance is the number of standardized genes, not sum of only two PCs.
    pcvar <- 100 * fit$sdev[1:2]^2 / nrow(mat_pca)
    coords <- data.frame(sample_id = rownames(fit$x), group = meta$group[match(rownames(fit$x), meta$sample_id)], PC1 = fit$x[,1], PC2 = fit$x[,2], row.names = NULL)
    write.csv(coords, file.path(out, paste0(stage, "_pca_coordinates.csv")), row.names = FALSE)
    plot <- ggplot(coords, aes(PC1, PC2, color = group)) + geom_point(size = 2) +
      labs(title = paste(cohort, stage), subtitle = "Centered and scaled genes; separate PCA per stage",
           x = sprintf("PC1 (%.1f%%)", pcvar[1]), y = sprintf("PC2 (%.1f%%)", pcvar[2])) + theme_bw()
    ggsave(file.path(out, paste0(stage, "_pca.png")), plot, width = 7, height = 5, dpi = 160)
    # MOSuite's histogram is a density curve for each sample. Compute curves
    # sample by sample to avoid a very large intermediate long-form table.
    curves <- do.call(rbind, lapply(seq_len(ncol(mat)), function(i) {
      d <- density(mat[,i], n = 512)
      data.frame(x = d$x, density = d$y, sample_id = meta$sample_id[i], group = meta$group[i])
    }))
    xlab <- if (stage == "before_tmm") "log2(CPM + 0.5), before TMM" else "voom log2 CPM, TMM normalized"
    plot <- ggplot(curves, aes(x, density, color = group, group = sample_id)) + geom_line(alpha = 0.45, linewidth = 0.35) +
      facet_wrap(~group) + labs(title = paste(cohort, stage), subtitle = "Each curve is one sample; retained genes", x = xlab, y = "Density") +
      theme_bw() + theme(legend.position = "none")
    ggsave(file.path(out, paste0(stage, "_density.png")), plot, width = 10, height = 5, dpi = 160)
  }
  writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
  message("TMM/voom and QC complete: ", cohort)
}
