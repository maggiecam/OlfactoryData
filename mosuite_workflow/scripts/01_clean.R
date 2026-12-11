#!/usr/bin/env Rscript
# Lesson: mosuite_workflow/lessons/01_clean.md
# Input: the GEO-derived count matrix and aligned metadata created by the
# preparation script. Output: checked copies and sample-level QC metrics.
# Run from the repository root: Rscript mosuite_workflow/scripts/01_clean.R
out <- "results/mosuite_workflow/clean"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
counts <- readRDS("data/derived/counts_ensembl.rds")
metadata <- read.csv("data/derived/sample_metadata.csv", stringsAsFactors = FALSE, check.names = FALSE)
# Preparation has already stripped Ensembl version suffixes and summed duplicates.
# Validate instead of silently applying MOSuite's duplicate aggregation again.
if (!is.matrix(counts) || is.null(rownames(counts)) || anyDuplicated(rownames(counts)) ||
    anyNA(counts) || any(!is.finite(counts)) || any(counts < 0) || any(counts != round(counts))) {
  stop("Counts must be a complete, nonnegative integer matrix with unique gene IDs.")
}
if (anyDuplicated(colnames(counts)) || anyDuplicated(metadata$sample_id) ||
    !setequal(colnames(counts), metadata$sample_id)) stop("Sample IDs do not match one-to-one.")
metadata <- metadata[match(colnames(counts), metadata$sample_id), , drop = FALSE]
stopifnot(identical(colnames(counts), metadata$sample_id))
qc <- data.frame(sample_id = metadata$sample_id, group = metadata$group,
                 library_size = colSums(counts), detected_genes = colSums(counts > 0))
if (any(qc$library_size == 0)) stop("A sample has zero library size.")
saveRDS(counts, file.path(out, "clean_counts.rds"))
write.csv(metadata, file.path(out, "sample_metadata.csv"), row.names = FALSE)
write.csv(qc, file.path(out, "sample_metrics.csv"), row.names = FALSE)
p <- ggplot2::ggplot(qc, ggplot2::aes(x = reorder(sample_id, library_size), y = library_size, fill = group)) +
  ggplot2::geom_col() + ggplot2::labs(title = "Assigned reads by sample", x = "Samples ordered by library size", y = "Assigned reads") +
  ggplot2::theme_bw() + ggplot2::theme(axis.text.x = ggplot2::element_blank(), axis.ticks.x = ggplot2::element_blank())
ggplot2::ggsave(file.path(out, "read_depth.png"), p, width = 10, height = 5, dpi = 160)
message("Clean validation: ", nrow(counts), " genes, ", ncol(counts), " samples; no automatic exclusions.")
