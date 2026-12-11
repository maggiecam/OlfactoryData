# Output guide

[Workflow overview](README.md) · [Start here](../README.md)

Outputs are generated locally under `results/mosuite_workflow/`; rerunning a stage replaces that stage's named files. They are excluded from Git. Find the producing script and interpretation here:

| Directory | Contents | Produced by / explained in |
| --- | --- | --- |
| `clean/` | Checked raw counts and metadata; sample metrics; read-depth bar plot. | [Clean script](scripts/01_clean.R) · [Lesson 1](lessons/01_clean.md) |
| `filtered/all_samples/` | Raw retained counts, matched metadata, per-gene filtering decisions and summary for all three groups. | [Filter script](scripts/02_filter.R) · [Lesson 2](lessons/02_filter.md) |
| `filtered/primary_cohort/` | The same artifacts, with filtering recalculated using only NP and Control_IT. | [Filter script](scripts/02_filter.R) · [Lesson 2](lessons/02_filter.md) |
| `normalized/all_samples/` | TMM factors, voom expression and weights; before/after PCA coordinates and figures; density plots; software record. | [Normalization script](scripts/03_normalize_qc.R) · [Lesson 3](lessons/03_normalize_qc.md) |
| `normalized/primary_cohort/` | The same artifacts, computed independently for the primary cohort. | [Normalization script](scripts/03_normalize_qc.R) · [Lesson 3](lessons/03_normalize_qc.md) |
| `batch_corrected/primary_cohort/` | Optional ComBat expression, metadata, batch-by-group table, before/after QC and software record; absent until run with verified batch information. | [Batch script](scripts/04_batch_correct_optional.R) · [Lesson 4](lessons/04_batch_correction.md) |
| `deseq2/primary_cohort/` | NP-versus-Control_IT results table, fitted DESeq2 object, MA plot and software record. | [DESeq2 script](scripts/05_differential_expression.R) · [Lesson 5](lessons/05_differential_expression.md) |

To inspect an RDS matrix or object in R, use `x <- readRDS("path/to/file.rds")`, then `dim(x)`, `head(x)`, or `str(x)`. CSV files can be opened in a spreadsheet or with `read.csv()`. Keep source inputs and raw counts distinct from transformed or corrected expression.
