# 3. Normalize and inspect PCA and distributions

[Previous: filter](02_filter.md) · [Next: batch](04_batch_correction.md) · [Code](../scripts/03_normalize_qc.R)

## Question

Can we account for differences in effective library size and examine how the samples relate to one another? TMM estimates sample-specific scaling factors that account for composition differences. `voom` uses effective library sizes (library size × TMM factor) to calculate log2 CPM expression and precision weights. It does not change the original raw counts.

## Run and read

```sh
Rscript --vanilla mosuite_workflow/scripts/03_normalize_qc.R
```

The [script](../scripts/03_normalize_qc.R) estimates TMM separately for each cohort using retained genes and full-library totals. It calls voom with quantile normalization disabled. Before TMM, the input to the plots is `log2(CPM + 0.5)`; after TMM it is voom log2 CPM. Voom has its own low-count adjustment, so these scales differ in more than just the factors. Each stage uses the same samples and retained genes within its cohort.

PCA follows the MOSuite approach of centering and scaling each variable gene; constant genes are excluded. Each PCA is fitted independently, so PC1 before and after need not point in the same direction or represent precisely the same variation. This matrix-based approach uses selected plot inputs and is not a claim of exact visual parity with MOSuite. All-sample and primary-cohort PCAs are also separate fits.

## Outputs

Each cohort directory under `results/mosuite_workflow/normalized/` contains:

| File | Meaning |
| --- | --- |
| `tmm_factors.csv` | One row per sample: raw library size, TMM factor, and their product (effective library size). |
| `voom_expression_and_weights.rds` | A limma object with log2 CPM expression (`E`) and precision weights (`weights`). These are not integer counts. |
| `before_tmm_pca.png`, `after_tmm_voom_pca.png` | Each point is a sample, colored by group. Axes show percent of variance explained by each PC. Separation can reflect biology, technical effects, or both. |
| `*_pca_coordinates.csv` | Sample IDs, groups, and PC1/PC2 coordinates, useful for identifying points. |
| `before_tmm_density.png`, `after_tmm_voom_density.png` | Each curve is one sample's distribution across retained genes, faceted by group. MOSuite calls this type of display a histogram, but it is a density plot. |
| `sessionInfo.txt` | R and package versions for this run. |

**Try it:** Identify two samples with unusual positions using the coordinates. Do the distribution curves become more similar? Similar curves do not prove the absence of batch effects or establish that a sample is good or bad.
