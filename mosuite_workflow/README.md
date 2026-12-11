# Workflow overview and setup

Return to [Start here](../README.md). Run all commands from the repository root. The lesson sequence takes you from the study inputs to an MA plot; batch correction is optional and is not needed for the main run.

## Prepare your environment

Use R 4.5 or later, the command-line `Rscript`, and the `shasum` utility. The core tutorial needs R packages `ggplot2`, `edgeR`, `limma`, and `DESeq2`. The optional batch lesson additionally uses `sva`. Install these using your institution's approved R/Bioconductor setup. The original analysis has additional dependencies and its own install script.

```r
install.packages("ggplot2")
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c("edgeR", "limma", "DESeq2", "sva"), ask = FALSE, update = FALSE)
```

Download and prepare public inputs, then run lessons one at a time:

```sh
Rscript --vanilla original_analysis/scripts/00_download_data.R
Rscript --vanilla original_analysis/scripts/01_prepare_data.R
Rscript --vanilla mosuite_workflow/scripts/01_clean.R
Rscript --vanilla mosuite_workflow/scripts/02_filter.R
Rscript --vanilla mosuite_workflow/scripts/03_normalize_qc.R
Rscript --vanilla mosuite_workflow/scripts/05_differential_expression.R
```

Alternatively `make all` runs those commands in sequence. The two preparation scripts write under shared `data/`; the tutorial writes under `results/mosuite_workflow/`. Rerunning a step overwrites its named outputs. Outputs are ignored by Git. Download and package installation require internet access. Processing time depends on the computer; normalization and DESeq2 may take several minutes.

## Lessons

1. [Clean and validate inputs](lessons/01_clean.md)
2. [Filter low-expression genes](lessons/02_filter.md)
3. [TMM, voom, PCA and distributions](lessons/03_normalize_qc.md)
4. [Optional batch correction](lessons/04_batch_correction.md)
5. [DESeq2 and MA plot](lessons/05_differential_expression.md)

[Output guide](OUTPUTS.md) | [Validation record](VALIDATION.md) | [Original analysis](../original_analysis/README.md)

## Provenance and boundaries

The matrix-level filtering and PCA choices are adapted from [MOSuite-filter-counts revision a20f231](https://github.com/NIDAP-Community/MOSuite-filter-counts/tree/a20f231f4593a80d3bf0a3d642df9de5d46a7de8), particularly `code/MOSuite/R/filter.R` and `plot_pca.R`. The [clean](https://github.com/NIDAP-Community/MOSuite-clean), [normalize](https://github.com/NIDAP-Community/MOSuite-normalize-counts), and [batch](https://github.com/NIDAP-Community/MOSuite-batch-correct-counts) wrappers informed the workflow. They normally use a MultiOmicDataSet; the tutorial uses matrices directly. TMM/voom with `normalize.method="none"` deliberately differs from the MOSuite wrapper's voom quantile default. Plot inputs are explicitly chosen and not claimed to be numerically identical to capsule plots. MOSuite is not installed in this environment, so full function-by-function parity with a pinned MOSuite runtime has not been validated.
