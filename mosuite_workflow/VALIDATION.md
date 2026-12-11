# Validation record

[Workflow overview](README.md)

Run on the prepared GSE136825 data with R 4.5.1 on 2026-12-11. Inputs passed their SHA-256 checks. The clean step checked 58,174 genes and 103 samples. The 1 CPM / 3 samples in at least one group rule retained 24,501 genes across all samples and 24,150 for the 70-sample primary cohort. The TMM/voom QC and DESeq2 scripts completed for their intended cohorts. The DESeq2 output contained 24,150 result rows; all had nonmissing p-values and adjusted p-values in this run. Package versions are recorded in the generated `sessionInfo.txt` files.

For both cohorts, retained feature IDs matched those returned by `remove_low_count_genes()` from the locally available MOSuite capsule source `/Users/maggiec/GitHub/Maggie/NIDAP/capsule-1952229/code/MOSuite/R/filter.R`, configured for 1 CPM and group-based minimum 3. Its SHA-256 was `1d3c760cf3a28a8e29dae9e0a18c86241f3a0c661bd57d639165eabab9abc642`. The corresponding filtered values were checked against the original raw matrix, and the DESeq2 object's counts were checked against the primary filtered matrix. This is a data-specific filtering comparison, not a full validation against a pinned installed MOSuite package.

The optional batch script was checked in an isolated temporary directory with synthetic, group-balanced batch labels: ComBat and the requested plot generation completed. A synthetic batch perfectly confounded with group was rejected. These are software checks only; they do not establish a real batch variable or validate correction on this study. No batch correction was applied to the study outputs.

All R scripts parsed; relative lesson links and the Makefile command sequence were checked. The original downstream pathway workflow was not rerun because its additional dependencies were unavailable in this environment. This record does not imply clinical or biological validation.
