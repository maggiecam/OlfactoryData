#!/usr/bin/env Rscript

# Fit the preregistered primary bulk-RNA-seq contrast: nasal polyp (NP) versus
# control inferior turbinate (Control_IT). CRSwNP_IT is retained in metadata but
# excluded here to avoid conflating tissue context with the primary question.
required <- c("DESeq2", "ggplot2", "pheatmap", "AnnotationDbi", "org.Hs.eg.db", "scales")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Install missing packages with original_analysis/scripts/install_dependencies.R: ", paste(missing, collapse = ", "))
suppressPackageStartupMessages({ library(DESeq2); library(ggplot2); library(pheatmap) })

dir.create("results/original_analysis/qc", recursive = TRUE, showWarnings = FALSE)
dir.create("results/original_analysis/deseq2", recursive = TRUE, showWarnings = FALSE)
counts <- readRDS("data/derived/counts_ensembl.rds")
metadata <- read.csv("data/derived/sample_metadata.csv", stringsAsFactors = FALSE, check.names = FALSE)

# Select and order only the two predefined groups. The explicit reference level
# makes positive log2 fold changes mean higher expression in NP tissue.
primary_metadata <- metadata[metadata$group %in% c("NP", "Control_IT"), ]
primary_metadata$group <- factor(primary_metadata$group, levels = c("Control_IT", "NP"))
rownames(primary_metadata) <- primary_metadata$sample_id
primary_counts <- counts[, primary_metadata$sample_id, drop = FALSE]
stopifnot(identical(colnames(primary_counts), rownames(primary_metadata)))

# Write transparent pre-model QC metrics. These are inspection aids, not rules
# that silently remove samples; sample exclusion requires a documented decision.
qc <- data.frame(
  sample_id = colnames(primary_counts), group = primary_metadata$group,
  library_size = colSums(primary_counts), detected_genes = colSums(primary_counts > 0),
  row.names = NULL
)
write.csv(qc, "results/original_analysis/qc/sample_qc_metrics.csv", row.names = FALSE)
p_library <- ggplot(qc, aes(group, library_size, fill = group)) + geom_boxplot(outlier.shape = NA) + geom_jitter(width = 0.12) +
  scale_y_continuous(labels = scales::label_number()) + labs(title = "Library-size distribution", x = NULL, y = "Assigned reads") + theme_bw() + theme(legend.position = "none")
ggsave("results/original_analysis/qc/library_size_by_group.png", p_library, width = 7, height = 5, dpi = 300)

# DESeq2's recommended filter retains genes with at least 10 reads in at least
# three samples. It reduces multiple-testing burden without using group effects.
keep <- rowSums(primary_counts >= 10L) >= 3L
dds <- DESeqDataSetFromMatrix(countData = round(primary_counts[keep, ]), colData = primary_metadata, design = ~ group)
dds <- DESeq(dds)

# VST is used only for visual QC; DESeq2 models original counts with its
# negative-binomial model above.
vsd <- vst(dds, blind = TRUE)
# This named contrast returns NP minus Control_IT, matching the stated direction.
res <- results(dds, contrast = c("group", "NP", "Control_IT"), alpha = 0.05)
res_df <- as.data.frame(res)
res_df$ensembl_gene_id <- rownames(res_df)

# MA plot requires fitted differential-expression results. Points are colored
# by adjusted p-value alone, not by the separate |log2FC| >= 1 output filter.
ma <- res_df[is.finite(res_df$baseMean) & res_df$baseMean > 0 & is.finite(res_df$log2FoldChange), ]
ma$significance <- ifelse(is.na(ma$padj), "Adjusted p unavailable",
                          ifelse(ma$padj < 0.05, "FDR < 0.05", "FDR >= 0.05"))
p_ma <- ggplot(ma, aes(baseMean, log2FoldChange, color = significance)) +
  geom_point(size = 0.55, alpha = 0.55) + geom_hline(yintercept = 0, linetype = "dashed") +
  scale_x_log10() + scale_color_manual(values = c("FDR < 0.05" = "#C43C39", "FDR >= 0.05" = "#777777", "Adjusted p unavailable" = "#C9C9C9")) +
  labs(title = "MA plot: NP versus Control_IT", subtitle = "Unshrunken DESeq2 log2 fold changes",
       x = "Mean normalized count", y = "log2 fold change (NP / Control_IT)", color = NULL) + theme_bw()
ggsave("results/original_analysis/qc/ma_NP_vs_Control_IT.png", p_ma, width = 8, height = 5, dpi = 200)

# Add stable gene symbols for interpretation while retaining Ensembl IDs as the
# unique analysis key. Symbols may be missing or non-unique, so they are never row names.
res_df$symbol <- AnnotationDbi::mapIds(org.Hs.eg.db, keys = res_df$ensembl_gene_id, keytype = "ENSEMBL", column = "SYMBOL", multiVals = "first")
res_df <- res_df[, c("ensembl_gene_id", "symbol", setdiff(names(res_df), c("ensembl_gene_id", "symbol")))]
res_df <- res_df[order(res_df$padj, res_df$pvalue, na.last = TRUE), ]
write.csv(res_df, "results/original_analysis/deseq2/NP_vs_Control_IT_all_genes.csv", row.names = FALSE)
significant <- subset(res_df, !is.na(padj) & padj < 0.05 & abs(log2FoldChange) >= 1)
write.csv(significant, "results/original_analysis/deseq2/NP_vs_Control_IT_fdr05_absLFC1.csv", row.names = FALSE)

# A heatmap of the strongest genes checks visually whether one sample dominates.
# It is descriptive and does not perform an additional statistical test.
top_n <- min(50L, nrow(res_df[!is.na(res_df$padj), ]))
if (top_n >= 2L) {
  top_ids <- head(res_df$ensembl_gene_id[!is.na(res_df$padj)], top_n)
  matrix_for_plot <- assay(vsd)[top_ids, , drop = FALSE]
  top_symbols <- res_df$symbol[match(top_ids, res_df$ensembl_gene_id)]
  rownames(matrix_for_plot) <- ifelse(is.na(top_symbols), top_ids, top_symbols)
  png("results/original_analysis/qc/top50_vst_heatmap.png", width = 1800, height = 1600, res = 200)
  pheatmap(matrix_for_plot, scale = "row", annotation_col = data.frame(group = primary_metadata$group, row.names = rownames(primary_metadata)), show_colnames = FALSE)
  dev.off()
}

# Save objects needed for pathway analysis and a full software record.
saveRDS(dds, "results/original_analysis/deseq2/primary_dds.rds")
saveRDS(res_df, "results/original_analysis/deseq2/NP_vs_Control_IT_results.rds")
writeLines(capture.output(sessionInfo()), "results/original_analysis/deseq2/sessionInfo.txt")
message("Primary DESeq2 complete: ", nrow(significant), " genes meet FDR < 0.05 and |log2FC| >= 1.")
