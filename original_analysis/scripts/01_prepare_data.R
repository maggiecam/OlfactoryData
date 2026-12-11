#!/usr/bin/env Rscript

# Convert the GEO featureCounts table and GEO series metadata into analysis-ready
# inputs. This script does no normalization or statistical testing.
raw_dir <- "data/raw"
derived_dir <- "data/derived"
dir.create(derived_dir, recursive = TRUE, showWarnings = FALSE)

counts_path <- file.path(raw_dir, "GSE136825_genecounts_20190903.txt.gz")
matrix_path <- file.path(raw_dir, "GSE136825_series_matrix.txt.gz")
if (!file.exists(counts_path) || !file.exists(matrix_path)) stop("Run original_analysis/scripts/00_download_data.R first.")

# GEO series matrices encode metadata as tab-separated lines beginning with a
# field name. This helper returns the sample-wise values for one requested field.
read_geo_field <- function(lines, field) {
  hit <- lines[startsWith(lines, paste0("!Sample_", field, "\t"))]
  if (length(hit) != 1L) stop("Expected one GEO metadata line for: ", field)
  values <- strsplit(hit, "\t", fixed = TRUE)[[1L]][-1L]
  gsub('^"|"$', "", values)
}

geo_lines <- readLines(gzfile(matrix_path), warn = FALSE)
metadata <- data.frame(
  geo_accession = read_geo_field(geo_lines, "geo_accession"),
  title = read_geo_field(geo_lines, "title"),
  sample_id = read_geo_field(geo_lines, "description"),
  source_name = read_geo_field(geo_lines, "source_name_ch1"),
  stringsAsFactors = FALSE,
  check.names = FALSE
)

# Group labels are derived solely from the submitter's source-name field. Keeping
# all three groups preserves the full study design while making the primary
# analysis selection explicit downstream.
metadata$group <- ifelse(
  metadata$source_name == "Nasal Polyp Tissue", "NP",
  ifelse(metadata$source_name == "Control Inferior Turbinate", "Control_IT",
         ifelse(metadata$source_name == "Nasal Polyp Inferior Turbinate", "CRSwNP_IT", NA_character_))
)
if (anyNA(metadata$group)) stop("An unrecognized GEO source_name was encountered; update the group mapping deliberately.")

# The sample title's final token is retained as a candidate subject key. It is
# useful for future paired analyses, but is not used in the unpaired primary model.
metadata$subject_key <- sub("^.* ", "", metadata$title)
metadata <- metadata[, c("sample_id", "geo_accession", "title", "subject_key", "source_name", "group")]

# Read only the count columns: the first six featureCounts columns are annotation,
# and remaining columns are integer counts labelled with '<sample_id>.bam'.
raw_counts <- read.delim(gzfile(counts_path), check.names = FALSE, stringsAsFactors = FALSE)
annotation <- raw_counts[, 1:6]
names(annotation)[1] <- "ensembl_gene_id_versioned"
count_columns <- seq.int(7L, ncol(raw_counts))
counts <- as.matrix(raw_counts[, count_columns])
storage.mode(counts) <- "integer"
colnames(counts) <- sub("\\.bam$", "", colnames(counts))

# featureCounts used versioned Ensembl IDs, whereas annotation packages use the
# stable unversioned IDs. Rare duplicate stable IDs are summed before modeling:
# they represent multiple featureCounts rows for one gene and must not be tested
# as independent genes.
annotation$ensembl_gene_id <- sub("\\..*$", "", annotation$ensembl_gene_id_versioned)
annotation$n_featurecounts_rows <- as.integer(table(annotation$ensembl_gene_id)[annotation$ensembl_gene_id])
if (anyDuplicated(annotation$ensembl_gene_id)) {
  counts <- rowsum(counts, group = annotation$ensembl_gene_id, reorder = FALSE)
  annotation <- annotation[!duplicated(annotation$ensembl_gene_id), ]
}
rownames(counts) <- annotation$ensembl_gene_id

# This is the essential provenance check: every count column must map once and
# only once to a GEO sample record, in the same set (not necessarily the same order).
if (anyDuplicated(metadata$sample_id)) stop("GEO metadata contains duplicate sample identifiers.")
if (!setequal(colnames(counts), metadata$sample_id)) stop("Count columns and GEO sample metadata do not match.")
metadata <- metadata[match(colnames(counts), metadata$sample_id), ]
stopifnot(identical(colnames(counts), metadata$sample_id))

# Verify the cohort counts reported by GEO before saving analysis inputs.
expected_groups <- c(Control_IT = 28L, CRSwNP_IT = 33L, NP = 42L)
observed_groups <- table(metadata$group)
if (!identical(as.integer(observed_groups[names(expected_groups)]), as.integer(expected_groups))) {
  stop("Unexpected group counts: ", paste(names(observed_groups), observed_groups, collapse = "; "))
}

saveRDS(counts, file.path(derived_dir, "counts_ensembl.rds"))
write.csv(annotation, file.path(derived_dir, "gene_annotation_featurecounts.csv"), row.names = FALSE)
write.csv(metadata, file.path(derived_dir, "sample_metadata.csv"), row.names = FALSE)

# A small text manifest records exact inputs and R version without embedding
# machine-specific paths in the analysis artifacts.
manifest <- c(
  "GSE136825 data preparation",
  paste("R:", R.version.string),
  paste("Samples:", nrow(metadata)),
  paste("Genes:", nrow(counts)),
  paste("Group counts:", paste(names(observed_groups), as.integer(observed_groups), collapse = "; ")),
  paste("Counts SHA-256:", system2("shasum", c("-a", "256", counts_path), stdout = TRUE))
)
writeLines(manifest, file.path(derived_dir, "analysis_manifest.txt"))
message("Prepared ", nrow(counts), " genes across ", ncol(counts), " samples.")
