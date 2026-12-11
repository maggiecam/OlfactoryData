#!/usr/bin/env Rscript

# Perform pathway analysis only after the primary DESeq2 model has completed.
# The ranked analysis uses every tested gene; over-representation uses the
# prespecified FDR and effect-size threshold used in the DE results table.
required <- c("clusterProfiler", "org.Hs.eg.db", "enrichplot", "ggplot2")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Install missing packages with original_analysis/scripts/install_dependencies.R: ", paste(missing, collapse = ", "))
suppressPackageStartupMessages({ library(clusterProfiler); library(org.Hs.eg.db); library(enrichplot); library(ggplot2) })

dir.create("results/original_analysis/pathways", recursive = TRUE, showWarnings = FALSE)
res <- readRDS("results/original_analysis/deseq2/NP_vs_Control_IT_results.rds")

# Map Ensembl IDs to Entrez IDs because the selected GO functions use Entrez
# identifiers. The mapping is saved so every dropped/unmapped gene is visible.
mapping <- bitr(res$ensembl_gene_id, fromType = "ENSEMBL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
write.csv(mapping, "results/original_analysis/pathways/ensembl_to_entrez_mapping.csv", row.names = FALSE)
res_mapped <- merge(res, mapping, by.x = "ensembl_gene_id", by.y = "ENSEMBL", all = FALSE)

# Over-representation considers only genes that pass both prespecified filters.
deg_entrez <- unique(subset(res_mapped, !is.na(padj) & padj < 0.05 & abs(log2FoldChange) >= 1)$ENTREZID)
background_entrez <- unique(res_mapped$ENTREZID)
if (length(deg_entrez) >= 10L) {
  ego <- enrichGO(gene = deg_entrez, universe = background_entrez, OrgDb = org.Hs.eg.db, keyType = "ENTREZID", ont = "BP", pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 0.05, readable = TRUE)
  write.csv(as.data.frame(ego), "results/original_analysis/pathways/go_bp_overrepresentation.csv", row.names = FALSE)
  if (nrow(as.data.frame(ego))) ggsave("results/original_analysis/pathways/go_bp_overrepresentation_dotplot.png", dotplot(ego, showCategory = 20), width = 9, height = 7, dpi = 300)
} else {
  writeLines("Fewer than 10 DE genes met the prespecified threshold; no GO over-representation analysis was run.", "results/original_analysis/pathways/go_bp_overrepresentation_note.txt")
}

# GSEA ranks all tested mapped genes by the signed Wald statistic. Duplicated
# Entrez IDs are resolved by retaining the largest absolute statistic.
ranked <- subset(res_mapped, !is.na(stat) & !is.na(ENTREZID), select = c("ENTREZID", "stat"))
ranked <- ranked[order(abs(ranked$stat), decreasing = TRUE), ]
ranked <- ranked[!duplicated(ranked$ENTREZID), ]
gene_list <- ranked$stat
names(gene_list) <- ranked$ENTREZID
gene_list <- sort(gene_list, decreasing = TRUE)
gsea <- gseGO(geneList = gene_list, OrgDb = org.Hs.eg.db, keyType = "ENTREZID", ont = "BP", pAdjustMethod = "BH", minGSSize = 10, maxGSSize = 500, eps = 0)
write.csv(as.data.frame(gsea), "results/original_analysis/pathways/go_bp_gsea.csv", row.names = FALSE)
if (nrow(as.data.frame(gsea))) ggsave("results/original_analysis/pathways/go_bp_gsea_dotplot.png", dotplot(gsea, showCategory = 20), width = 9, height = 7, dpi = 300)
writeLines(capture.output(sessionInfo()), "results/original_analysis/pathways/sessionInfo.txt")
message("Pathway analysis complete.")
