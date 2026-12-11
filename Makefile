# Run from the project root. Optional batch correction requires verified metadata
# and is intentionally not part of the default workflow.
.PHONY: all download prepare clean-inputs filter normalize deseq2 original-qc original-deseq2 original-pathways
all: deseq2

download:
	Rscript --vanilla original_analysis/scripts/00_download_data.R
prepare: download
	Rscript --vanilla original_analysis/scripts/01_prepare_data.R
clean-inputs: prepare
	Rscript --vanilla mosuite_workflow/scripts/01_clean.R
filter: clean-inputs
	Rscript --vanilla mosuite_workflow/scripts/02_filter.R
normalize: filter
	Rscript --vanilla mosuite_workflow/scripts/03_normalize_qc.R
deseq2: normalize
	Rscript --vanilla mosuite_workflow/scripts/05_differential_expression.R
original-qc: prepare
	Rscript --vanilla original_analysis/scripts/01_qc_plots.R
original-deseq2: original-qc
	Rscript --vanilla original_analysis/scripts/02_primary_deseq2.R
original-pathways: original-deseq2
	Rscript --vanilla original_analysis/scripts/03_pathway_analysis.R
