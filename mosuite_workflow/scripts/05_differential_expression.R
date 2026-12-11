#!/usr/bin/env Rscript
# Lesson: mosuite_workflow/lessons/05_differential_expression.md
# Input: primary-cohort filtered raw counts. Output: DESeq2 table and MA plot.
# Run: Rscript mosuite_workflow/scripts/05_differential_expression.R
suppressPackageStartupMessages(library(DESeq2))
in_dir <- "results/mosuite_workflow/filtered/primary_cohort"
out <- "results/mosuite_workflow/deseq2/primary_cohort"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
counts <- readRDS(file.path(in_dir, "filtered_raw_counts.rds"))
meta <- read.csv(file.path(in_dir, "sample_metadata.csv"), check.names = FALSE)
stopifnot(identical(colnames(counts), meta$sample_id))
# The model fits raw counts; voom or ComBat expression cannot replace them.
meta$group <- factor(meta$group, levels = c("Control_IT", "NP"))
rownames(meta) <- meta$sample_id
dds <- DESeqDataSetFromMatrix(counts, meta, design = ~ group)
dds <- DESeq(dds)
res <- results(dds, contrast = c("group", "NP", "Control_IT"), alpha = 0.05)
table <- as.data.frame(res)
table$ensembl_gene_id <- rownames(table)
table <- table[, c("ensembl_gene_id", setdiff(names(table), "ensembl_gene_id"))]
table <- table[order(table$padj, table$pvalue, na.last = TRUE), ]
write.csv(table, file.path(out, "NP_vs_Control_IT_all_genes.csv"), row.names = FALSE)
saveRDS(dds, file.path(out, "primary_dds.rds"))
# MA: positive M means higher NP expression. Color is FDR only; missing adjusted
# p-values are shown separately. Fold changes are unshrunken.
ma <- table[is.finite(table$baseMean) & table$baseMean > 0 & is.finite(table$log2FoldChange), ]
ma$FDR <- ifelse(is.na(ma$padj), "Unavailable", ifelse(ma$padj < 0.05, "< 0.05", ">= 0.05"))
p <- ggplot2::ggplot(ma, ggplot2::aes(baseMean, log2FoldChange, color = FDR)) +
  ggplot2::geom_point(size = 0.5, alpha = 0.5) + ggplot2::geom_hline(yintercept = 0, linetype = "dashed") +
  ggplot2::scale_x_log10() + ggplot2::scale_color_manual(values = c("< 0.05" = "#bd3c3c", ">= 0.05" = "#777777", "Unavailable" = "#cccccc")) +
  ggplot2::labs(title = "NP versus Control_IT", subtitle = "Unshrunken DESeq2 log2 fold changes", x = "Mean normalized count", y = "log2 fold change (NP / Control_IT)") + ggplot2::theme_bw()
ggplot2::ggsave(file.path(out, "ma_plot.png"), p, width = 8, height = 5, dpi = 160)
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
message("DESeq2 complete: ", nrow(table), " retained genes in results (some p-values may be missing).")
