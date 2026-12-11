#!/usr/bin/env Rscript

# A BEGINNER-FRIENDLY GSE136825 ANALYSIS
# =======================================
#
# This single script performs one simple analysis:
#   nasal polyp tissue (NP) versus control inferior turbinate (Control_IT).
#
# It downloads the public GEO files if they are not already present, makes a
# sample sheet, runs DESeq2, and saves three easy-to-inspect outputs:
#   1. a PCA plot, 2. a volcano plot, and 3. a CSV table of all genes.
#
# Before running this script, install the two packages below ONCE:
#
#   install.packages("ggplot2")
#   if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
#   BiocManager::install("DESeq2")
#
# Then run this file from the project folder with:
#
#   Rscript simple_gse136825_analysis.R


# ---- 1. Check that the required R packages are available -------------------
# We stop early with a helpful message rather than allowing a cryptic error
# later in the analysis.
needed_packages <- c("DESeq2", "ggplot2")
missing_packages <- needed_packages[!vapply(needed_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages) > 0) {
  stop(
    "Please install these packages first: ", paste(missing_packages, collapse = ", "),
    "\nSee the installation commands at the top of this file."
  )
}

library(DESeq2)
library(ggplot2)


# ---- 2. Define folders and download the public GEO files -------------------
# `data/raw` contains the original downloaded files. `results/original_analysis/simple_results` is where
# this short tutorial writes its results. Keeping them separate avoids mixing
# inputs with outputs.
raw_folder <- "data/raw"
results_folder <- "results/original_analysis/simple_results"
dir.create(raw_folder, recursive = TRUE, showWarnings = FALSE)
dir.create(results_folder, recursive = TRUE, showWarnings = FALSE)

counts_file <- file.path(raw_folder, "GSE136825_genecounts_20190903.txt.gz")
metadata_file <- file.path(raw_folder, "GSE136825_series_matrix.txt.gz")

# These are the official NCBI GEO download locations for this study.
counts_url <- "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE136nnn/GSE136825/suppl/GSE136825_genecounts_20190903.txt.gz"
metadata_url <- "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE136nnn/GSE136825/matrix/GSE136825_series_matrix.txt.gz"

# Download each file only when it is absent, so rerunning the script is quick.
if (!file.exists(counts_file)) download.file(counts_url, counts_file, mode = "wb")
if (!file.exists(metadata_file)) download.file(metadata_url, metadata_file, mode = "wb")


# ---- 3. Read the count matrix ------------------------------------------------
# The first six columns describe genes. Every column after that is one sample.
raw_counts <- read.delim(gzfile(counts_file), check.names = FALSE, stringsAsFactors = FALSE)
count_matrix <- as.matrix(raw_counts[, 7:ncol(raw_counts)])
storage.mode(count_matrix) <- "integer"

# The sample names in the count table end in '.bam'; GEO metadata does not.
colnames(count_matrix) <- sub("\\.bam$", "", colnames(count_matrix))

# Gene IDs have a version suffix, for example ENSG00000123456.7. Remove the
# suffix so that each row has a stable Ensembl gene identifier.
gene_ids <- sub("\\..*$", "", raw_counts[[1]])

# Some stable Ensembl IDs occur more than once in the featureCounts table.
# Add their counts together so DESeq2 sees one row per gene.
count_matrix <- rowsum(count_matrix, group = gene_ids, reorder = FALSE)


# ---- 4. Build a sample sheet from GEO metadata ------------------------------
# GEO stores sample metadata in lines beginning with '!Sample_'. This small
# helper extracts one metadata field and returns one value per sample.
get_geo_field <- function(lines, field_name) {
  line <- lines[startsWith(lines, paste0("!Sample_", field_name, "\t"))]
  if (length(line) != 1) stop("Could not find exactly one GEO field named: ", field_name)
  values <- strsplit(line, "\t", fixed = TRUE)[[1]][-1]
  gsub('^"|"$', "", values)
}

geo_lines <- readLines(gzfile(metadata_file), warn = FALSE)
samples <- data.frame(
  sample_id = get_geo_field(geo_lines, "description"),
  tissue = get_geo_field(geo_lines, "source_name_ch1"),
  stringsAsFactors = FALSE
)

# Assign simple group labels based on GEO's submitted tissue descriptions.
# This dataset has three groups, but this beginner analysis uses only NP and
# Control_IT so the question and statistical model remain simple.
samples$group <- ifelse(
  samples$tissue == "Nasal Polyp Tissue", "NP",
  ifelse(samples$tissue == "Control Inferior Turbinate", "Control_IT", "Other")
)

# Keep only the 42 NP samples and 28 control samples for the main comparison.
samples <- samples[samples$group %in% c("NP", "Control_IT"), ]
samples$group <- factor(samples$group, levels = c("Control_IT", "NP"))
rownames(samples) <- samples$sample_id

# Put count columns into exactly the same order as the sample-sheet rows. This
# alignment is essential: each sample's counts must match its group label.
if (!all(samples$sample_id %in% colnames(count_matrix))) {
  stop("At least one metadata sample is absent from the count matrix.")
}
count_matrix <- count_matrix[, samples$sample_id, drop = FALSE]
stopifnot(identical(colnames(count_matrix), rownames(samples)))

# Save the sample sheet so you can inspect which samples entered the analysis.
write.csv(samples, file.path(results_folder, "sample_sheet.csv"), row.names = FALSE)
print(table(samples$group))


# ---- 5. Filter very low-count genes -----------------------------------------
# Genes with almost no reads have little power and add many unnecessary tests.
# This simple rule keeps genes with at least 10 reads in at least 3 samples.
keep_gene <- rowSums(count_matrix >= 10) >= 3
count_matrix <- count_matrix[keep_gene, ]
message("Genes kept for DESeq2: ", nrow(count_matrix))


# ---- 6. Run DESeq2 -----------------------------------------------------------
# DESeq2 models raw integer counts. It automatically estimates library-size
# normalization factors and the gene-specific variability needed for testing.
# The reference level is Control_IT, so a positive log2 fold change means the
# gene is more highly expressed in NP tissue.
dds <- DESeqDataSetFromMatrix(
  countData = count_matrix,
  colData = samples,
  design = ~ group
)
dds <- DESeq(dds)

# Request the explicit contrast NP minus Control_IT. padj is the FDR-adjusted
# p-value; values below 0.05 are a common starting threshold.
de_results <- results(dds, contrast = c("group", "NP", "Control_IT"))
de_table <- as.data.frame(de_results)
de_table$ensembl_gene_id <- rownames(de_table)
de_table <- de_table[, c("ensembl_gene_id", setdiff(names(de_table), "ensembl_gene_id"))]
de_table <- de_table[order(de_table$padj, na.last = TRUE), ]
write.csv(de_table, file.path(results_folder, "NP_vs_Control_IT_DESeq2_results.csv"), row.names = FALSE)

# Count genes with FDR below 5%. This does not prove biological importance;
# inspect effect sizes, QC, and external validation before drawing conclusions.
significant <- subset(de_table, !is.na(padj) & padj < 0.05)
message("Genes with FDR-adjusted p-value < 0.05: ", nrow(significant))


# ---- 7. Make a PCA plot for sample-level QC ---------------------------------
# PCA uses a transformed version of the counts only for visualization. It helps
# reveal whether samples separate by group or whether an unexpected outlier is
# present. It is not the differential-expression statistical test.
vsd <- vst(dds, blind = TRUE)
pca_data <- plotPCA(vsd, intgroup = "group", returnData = TRUE)
percent_variance <- round(100 * attr(pca_data, "percentVar"))
pca_plot <- ggplot(pca_data, aes(PC1, PC2, color = group)) +
  geom_point(size = 3) +
  labs(
    title = "GSE136825: PCA of primary comparison",
    x = paste0("PC1 (", percent_variance[1], "% variance)"),
    y = paste0("PC2 (", percent_variance[2], "% variance)")
  ) +
  theme_bw()
ggsave(file.path(results_folder, "PCA_NP_vs_Control_IT.png"), pca_plot, width = 7, height = 5, dpi = 300)


# ---- 8. Make a volcano plot --------------------------------------------------
# A volcano plot combines statistical evidence (-log10 adjusted p-value) and
# effect size (log2 fold change). Red points meet FDR < 0.05.
volcano_data <- de_table
volcano_data$significant <- !is.na(volcano_data$padj) & volcano_data$padj < 0.05
volcano_data$minus_log10_padj <- -log10(pmax(volcano_data$padj, .Machine$double.xmin))
volcano_plot <- ggplot(volcano_data, aes(log2FoldChange, minus_log10_padj, color = significant)) +
  geom_point(alpha = 0.5, size = 1) +
  scale_color_manual(values = c("FALSE" = "grey70", "TRUE" = "firebrick")) +
  labs(
    title = "GSE136825: NP versus control inferior turbinate",
    x = "log2 fold change (NP / Control_IT)",
    y = "-log10(FDR-adjusted p-value)",
    color = "FDR < 0.05"
  ) +
  theme_bw()
ggsave(file.path(results_folder, "volcano_NP_vs_Control_IT.png"), volcano_plot, width = 7, height = 5, dpi = 300)


# ---- 9. Record the R package versions ----------------------------------------
# This makes it easier to reproduce or troubleshoot the analysis later.
writeLines(capture.output(sessionInfo()), file.path(results_folder, "sessionInfo.txt"))
message("Finished. Open the files in 'results/original_analysis/simple_results' to inspect the analysis.")
