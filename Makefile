# Each target declares the file created by one reproducible analysis stage.
.PHONY: all download prepare deseq2 pathways clean

all: pathways

download:
	Rscript scripts/00_download_data.R

prepare: download
	Rscript scripts/01_prepare_data.R

deseq2: prepare
	Rscript scripts/02_primary_deseq2.R

pathways: deseq2
	Rscript scripts/03_pathway_analysis.R

# This removes only recreatable outputs, never downloaded GEO inputs.
clean:
	rm -rf data/derived/* results/*
	touch data/derived/.gitkeep results/.gitkeep
