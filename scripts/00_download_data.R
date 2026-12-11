#!/usr/bin/env Rscript

# Download the two public GEO inputs needed by this project. Keeping the URLs
# and expected SHA-256 checksums here makes a clean-clone rerun auditable.
options(timeout = 600)
raw_dir <- "data/raw"
dir.create(raw_dir, recursive = TRUE, showWarnings = FALSE)

files <- data.frame(
  name = c("GSE136825_genecounts_20190903.txt.gz", "GSE136825_series_matrix.txt.gz"),
  url = c(
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE136nnn/GSE136825/suppl/GSE136825_genecounts_20190903.txt.gz",
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE136nnn/GSE136825/matrix/GSE136825_series_matrix.txt.gz"
  ),
  sha256 = c(
    "5c140fa9a7073fad54dd5ce55caad814e6067f83faa52cbd1ca9f0ec672ec0c2",
    "615dd6c74aa35b889ae99d8ccaef87a91c5a309036f549dfa58e5c40b27bb227"
  ),
  stringsAsFactors = FALSE
)

# Use a temporary filename so an interrupted transfer can never masquerade as a
# valid input on the next run.
for (i in seq_len(nrow(files))) {
  destination <- file.path(raw_dir, files$name[i])
  temporary <- paste0(destination, ".part")
  if (!file.exists(destination)) {
    message("Downloading ", files$name[i])
    status <- try(utils::download.file(files$url[i], temporary, mode = "wb", quiet = FALSE), silent = TRUE)
    if (inherits(status, "try-error") || !file.exists(temporary)) stop("Download failed: ", files$url[i])
    file.rename(temporary, destination)
  }
}

# SHA-256 is calculated by the system utility because base R has no SHA-256 API.
# A mismatch stops the workflow before potentially altered data are analyzed.
sha256 <- function(path) {
  output <- system2("shasum", c("-a", "256", path), stdout = TRUE, stderr = TRUE)
  if (length(output) != 1L || !grepl("^[0-9a-f]{64} ", output)) stop("Could not calculate SHA-256 for ", path)
  sub(" .*", "", output)
}
observed <- vapply(file.path(raw_dir, files$name), sha256, character(1))
if (!identical(unname(observed), files$sha256)) {
  stop("GEO input checksum differs from the version validated by this project. Review the change before proceeding.")
}
write.csv(cbind(files, observed_sha256 = observed), file.path(raw_dir, "download_manifest.csv"), row.names = FALSE)
message("Inputs downloaded and checksum-validated.")
