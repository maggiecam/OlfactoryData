#!/usr/bin/env Rscript
# Lesson: mosuite_workflow/lessons/02_filter.md
# Input: checked raw counts and metadata. Output: gene decisions, filtered raw
# counts and matched metadata for all samples and the primary comparison.
# Run: Rscript mosuite_workflow/scripts/02_filter.R
counts <- readRDS("results/mosuite_workflow/clean/clean_counts.rds")
metadata <- read.csv("results/mosuite_workflow/clean/sample_metadata.csv", check.names = FALSE)
stopifnot(identical(colnames(counts), metadata$sample_id))
for (cohort in c("all_samples", "primary_cohort")) {
  chosen <- if (cohort == "all_samples") rep(TRUE, nrow(metadata)) else metadata$group %in% c("Control_IT", "NP")
  meta <- metadata[chosen, , drop = FALSE]
  raw <- counts[, meta$sample_id, drop = FALSE]
  # CPM uses the total assigned reads before filtering. It is used only to
  # decide which genes to retain; the output values remain raw counts.
  cpm <- edgeR::cpm(raw)
  group_pass <- sapply(unique(meta$group), function(g) rowSums(cpm[, meta$group == g, drop = FALSE] >= 1))
  if (is.null(dim(group_pass))) group_pass <- matrix(group_pass, ncol = 1, dimnames = list(NULL, unique(meta$group)))
  keep <- rowSums(group_pass >= 3) >= 1
  if (!any(keep)) stop("No genes passed the filter for ", cohort)
  out <- file.path("results/mosuite_workflow/filtered", cohort)
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  decisions <- data.frame(ensembl_gene_id = rownames(raw), group_pass, retained = keep, check.names = FALSE)
  names(decisions)[2:(ncol(decisions)-1)] <- paste0("samples_ge_1_cpm_", colnames(group_pass))
  write.csv(decisions, file.path(out, "gene_filter_decisions.csv"), row.names = FALSE)
  write.csv(meta, file.path(out, "sample_metadata.csv"), row.names = FALSE)
  saveRDS(raw[keep, , drop = FALSE], file.path(out, "filtered_raw_counts.rds"))
  write.csv(data.frame(cohort = cohort, samples = ncol(raw), genes_before = nrow(raw), genes_retained = sum(keep)), file.path(out, "filter_summary.csv"), row.names = FALSE)
  message(cohort, ": retained ", sum(keep), " / ", nrow(raw), " genes.")
}
