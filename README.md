# Tutorial: RNA-seq quality control and differential expression

This tutorial follows public bulk RNA-seq data from [GEO GSE136825](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE136825), from counts through cleaning, filtering, TMM normalization, quality-control plots, and DESeq2. The guiding question is: **How does expression in nasal polyp tissue differ from control inferior turbinate tissue?** This is an observational comparison of different tissue sites as well as disease groups; it cannot by itself establish cause or separate tissue and disease effects.

## Start here

1. Read the [workflow overview and setup](mosuite_workflow/README.md).
2. Follow the numbered lessons: [clean](mosuite_workflow/lessons/01_clean.md), [filter](mosuite_workflow/lessons/02_filter.md), [normalize and inspect QC](mosuite_workflow/lessons/03_normalize_qc.md), [consider batch effects](mosuite_workflow/lessons/04_batch_correction.md), and [differential expression](mosuite_workflow/lessons/05_differential_expression.md).
3. Use the [output guide](mosuite_workflow/OUTPUTS.md) to find what each generated file means and which script made it.

Each lesson links to the code that runs it. Work from the repository root, and inspect the output before moving on; scripts do not automatically remove samples based on QC plots.

```text
GEO counts + metadata -> clean/check -> filter -> TMM + voom -> QC plots
                                         |
                                         +-> raw retained counts -> DESeq2 -> MA plot
                         normalized expression -> optional ComBat (only with valid batch metadata)
```

The three groups are NP (nasal polyp tissue, 42), Control_IT (control inferior turbinate, 28), and CRSwNP_IT (inferior turbinate from patients with nasal polyps, 33). The primary DESeq2 comparison is NP versus Control_IT; the all-sample QC retains all three groups.

The [earlier analysis](original_analysis/README.md) is kept separately for reference. Tutorial results are written under `results/mosuite_workflow/`, and are not committed to Git. The tutorial is an adaptation of MOSuite matrix-level operations; no MultiOmicDataSet is constructed. TMM replaces the MOSuite normalization wrapper's quantile default. See the [workflow overview](mosuite_workflow/README.md) for source provenance and validation limits.
