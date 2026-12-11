# 1. Clean and validate the counts

[Overview](../README.md) · [Next: filtering](02_filter.md) · [Code](../scripts/01_clean.R)

## Question

Do the gene-by-sample counts and sample metadata describe the same samples, and are the values suitable for a count model? Each row of the count matrix is an Ensembl gene ID; each column is a sample. Each metadata row describes one sample.

## Inputs and code

First run the [download](../../original_analysis/scripts/00_download_data.R) and [preparation](../../original_analysis/scripts/01_prepare_data.R) commands in the [setup](../README.md). Preparation reads the public GEO files, aligns sample IDs, removes Ensembl version suffixes and sums duplicate stable IDs. It checks group sizes. The cleaned step validates those results rather than aggregating a second time; it checks IDs, count integrity and sample alignment, and stops on errors.

```sh
Rscript --vanilla mosuite_workflow/scripts/01_clean.R
```

Read the [validation code](../scripts/01_clean.R) to see exactly which checks are performed. It does not automatically delete samples or genes based on a plot.

## Outputs and interpretation

Files are under `results/mosuite_workflow/clean/`:

| File | What it shows |
| --- | --- |
| `clean_counts.rds` | Validated raw gene counts; rows are genes and columns are samples. |
| `sample_metadata.csv` | One aligned row per count-matrix sample. |
| `sample_metrics.csv` | Assigned reads (`library_size`) and genes with count > 0 (`detected_genes`) per sample. |
| `read_depth.png` | One bar per sample, ordered by total assigned reads and colored by group. A small bar prompts investigation; it is not an automatic exclusion. |

**Try it:** Count the samples in each group in the metadata. Why would a model be wrong if sample labels were assigned to columns in the wrong order? Which sample has the smallest library, and does that alone establish it is unusable?
