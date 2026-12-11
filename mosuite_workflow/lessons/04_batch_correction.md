# 4. Consider batch effects (optional)

[Previous: normalize](03_normalize_qc.md) · [Next: DESeq2](05_differential_expression.md) · [Code](../scripts/04_batch_correct_optional.R)

## Question

Could a documented technical factor—such as processing date or sequencing batch—affect expression? A PCA pattern by itself is not a batch identifier. The project's prepared GEO metadata does not contain a verified batch field, so this step is **disabled by default**. Investigate the original study and metadata before deciding whether batch correction is appropriate.

If batch and biological group are perfectly confounded, their effects cannot be separated. Even when the model is full rank, sparse or unbalanced batches can make correction unreliable. Check sample counts by batch and group and preserve biological group in the model.

## Optional run

Provide a CSV with exactly one row for each primary-cohort sample, the original `sample_id` and `group` columns, and a documented batch column. Do not invent batch values. After reviewing its provenance:

```sh
Rscript --vanilla mosuite_workflow/scripts/04_batch_correct_optional.R path/to/verified_metadata.csv batch_column
```

The [script](../scripts/04_batch_correct_optional.R) checks IDs and group labels, requires at least two samples per batch, rejects a rank-deficient batch/group design, and applies `sva::ComBat` to TMM/voom log-expression with group as a covariate. It writes corrected expression, the metadata and batch-by-group table, PCA coordinates and PCA/density plots before and after correction, and session information under `results/mosuite_workflow/batch_corrected/primary_cohort/`.

These checks do not guarantee valid correction. Compare plots, inspect the design, and document the batch source and rationale. Corrected log-expression is **not** input to DESeq2. If batch is suitable for count modeling, consider it as a design term in DESeq2.

**Try it:** Sketch a table in which every NP is in batch A and every control is in batch B. Why can a model not decide whether their difference is due to group or batch?
