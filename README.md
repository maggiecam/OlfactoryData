# GSE136825: chronic rhinosinusitis with nasal polyps

This project reproducibly analyzes the processed bulk RNA-seq gene counts from [GEO GSE136825](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE136825). The study used SMART-Seq v2 libraries sequenced on Illumina HiSeq 4000 and aligned reads to GRCh38 with gene counts from featureCounts on GENCODE v26.

## Scientific scope

The preregistered primary comparison is **nasal polyp tissue (NP, n = 42)** versus **control inferior turbinate (Control_IT, n = 28)**. The supplied count matrix also contains nasal-polyp inferior-turbinate samples (CRSwNP_IT, n = 33). These counts are reconstructed directly from the submitted GEO sample metadata; they take precedence over abbreviated counts in secondary descriptions. CRSwNP_IT samples are deliberately excluded from the first differential-expression model because they are a different tissue/clinical context and should only be used in a separately specified sensitivity or paired analysis.

The workflow performs:

1. Download and checksum validation of the GEO count matrix and series metadata.
2. Explicit reconstruction and validation of the sample sheet from GEO metadata.
3. Count-level QC, low-expression filtering, PCA, and sample/library summaries.
4. DESeq2 differential expression (NP relative to Control_IT).
5. Gene Ontology over-representation and ranked GSEA on the primary contrast.

## Reproduce

Use R 4.5 or later. Install the required CRAN and Bioconductor packages once:

```sh
Rscript scripts/install_dependencies.R
```

Run every analysis stage from the repository root:

```sh
Rscript scripts/00_download_data.R
Rscript scripts/01_prepare_data.R
Rscript scripts/02_primary_deseq2.R
Rscript scripts/03_pathway_analysis.R
```

Or, after `make` is available, run `make all`. Results are written only under `results/`; inputs and derived intermediates are excluded from Git.

For a smaller, beginner-oriented analysis in one file, use `simple_gse136825_analysis.R`. It runs only the primary DESeq2 comparison and creates a PCA, volcano plot, and results CSV in `simple_results/`.

## Outputs

- `results/qc/`: library size, detected-gene, and PCA figures.
- `results/deseq2/`: the complete DESeq2 table and FDR-significant subset.
- `results/pathways/`: GO enrichment and ranked GSEA results.
- `data/derived/sample_metadata.csv`: auditable sample-group assignment.
- `data/derived/analysis_manifest.txt`: input checksums and software versions.

## Important interpretation boundary

This is a tissue-level observational contrast. It can identify associations with CRSwNP nasal polyp tissue, but it cannot distinguish cell-composition changes from within-cell-type regulation or establish causality. Inspect the QC plots before interpreting differential-expression or enrichment results.
