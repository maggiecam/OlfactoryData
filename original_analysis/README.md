# Earlier analysis

These are the scripts created before the matrix-based MOSuite tutorial. They are retained for comparison, including the earlier VST QC and pathway workflow. Run from the repository root. Their results now go under `results/original_analysis/`; shared GEO inputs and prepared data remain in `data/`.

```sh
Rscript --vanilla original_analysis/scripts/install_dependencies.R
Rscript --vanilla original_analysis/scripts/00_download_data.R
Rscript --vanilla original_analysis/scripts/01_prepare_data.R
Rscript --vanilla original_analysis/scripts/01_qc_plots.R
Rscript --vanilla original_analysis/scripts/02_primary_deseq2.R
Rscript --vanilla original_analysis/scripts/03_pathway_analysis.R
```

The earlier filter is at least 10 raw counts in 3 samples, and its PCA uses DESeq2 VST. These choices differ from the tutorial filter and TMM/voom, so outputs should not be assumed interchangeable. The standalone introductory script is `original_analysis/simple_gse136825_analysis.R` and writes to `results/original_analysis/simple_results/`. [Return to the tutorial](../README.md).
