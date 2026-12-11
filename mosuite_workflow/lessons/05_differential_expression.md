# 5. Differential expression and the MA plot

[Previous: batch](04_batch_correction.md) · [Overview](../README.md) · [Code](../scripts/05_differential_expression.R) · [Output guide](../OUTPUTS.md)

## Question

Which retained genes show evidence of different expression in NP relative to Control_IT? The comparison also contrasts different tissue sites, so results are associations with this combined tissue/disease contrast.

## Run and read

```sh
Rscript --vanilla mosuite_workflow/scripts/05_differential_expression.R
```

The [script](../scripts/05_differential_expression.R) uses **filtered raw counts**, not voom or ComBat values. DESeq2 estimates its own normalization factors and fits a negative-binomial model with group as the only design term. The explicit contrast is NP versus Control_IT: a positive log2 fold change means higher expression in NP.

## Outputs

Files are under `results/mosuite_workflow/deseq2/primary_cohort/`:

| File | Meaning |
| --- | --- |
| `NP_vs_Control_IT_all_genes.csv` | One row per retained gene. `baseMean` is mean normalized count; `log2FoldChange` is unshrunken; `pvalue` and `padj` are the raw and multiple-testing-adjusted p-values. Missing values can occur, including through independent filtering or outlier handling. |
| `ma_plot.png` | Each point is a gene. The x-axis is mean normalized count on a log scale; the y-axis is unshrunken NP/control log2 fold change. Color indicates adjusted p < 0.05, ≥ 0.05, or unavailable. There is no fold-change cutoff in the coloring. |
| `primary_dds.rds` | The fitted DESeq2 object for inspection in R. |
| `sessionInfo.txt` | R and package versions. |

**Try it:** Find an upregulated and a downregulated gene with available adjusted p-values. What direction does each estimate represent? Why might a large fold change at low counts be uncertain? How does the tissue-site difference limit your interpretation?
