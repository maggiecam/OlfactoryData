# 2. Filter low-expression genes

[Previous: clean](01_clean.md) · [Next: normalize](03_normalize_qc.md) · [Code](../scripts/02_filter.R)

## Question

Which genes have enough observed expression to be useful for downstream analysis? Counts per million (CPM) divides a gene's count by the sample's total assigned counts and multiplies by one million. This helps compare expression against a threshold across samples of different library sizes.

## Run and read

```sh
Rscript --vanilla mosuite_workflow/scripts/02_filter.R
```

In the [filtering code](../scripts/02_filter.R), find the `edgeR::cpm` calculation and `group_pass`. A gene is retained if **CPM ≥ 1 in at least 3 samples in at least one group**. It need not pass in every group: that allows a gene largely expressed in one condition to be retained. CPM is calculated using the full assigned-read library before filtering. The output retains the original raw counts, not CPM.

The rule is applied twice: all 103 samples across three groups, and the 70-sample primary cohort across Control_IT and NP only. The sets can differ because the groups and sample sets differ. No samples are removed.

## Outputs

Under `results/mosuite_workflow/filtered/`, each cohort has:

| File | Meaning |
| --- | --- |
| `filtered_raw_counts.rds` | Original integer counts for retained genes; input to DESeq2. |
| `sample_metadata.csv` | Metadata in the same order as count columns. |
| `gene_filter_decisions.csv` | For every original gene, the count of samples meeting CPM ≥ 1 in each group and whether it was retained. |
| `filter_summary.csv` | Sample count and numbers of genes before and after filtering. |

**Try it:** Find a gene retained because only one group meets the rule, and a gene that fails in every group. Compare retained gene counts between cohorts. Why might a gene retained in the all-sample set be absent from the primary set?
