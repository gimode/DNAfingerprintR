# ==============================================================================
# Title:       Install packages
# Author:      Davis Gimode
# Description: This script installs every package the pipeline and its tools
#              need. Run it once from the project root:
#                source("tools/install_packages.R")
# ==============================================================================

cran_packages <- c("tidyverse", "reshape2", "RColorBrewer", "dendextend", "yaml",
                   "Matrix", "matrixcalc", "stringr", "rgl", "remotes")
bioc_packages <- c("SNPRelate", "impute")

missing_cran <- cran_packages[!vapply(cran_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_cran) > 0) install.packages(missing_cran)

missing_bioc <- bioc_packages[!vapply(bioc_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_bioc) > 0) {
  if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
  BiocManager::install(missing_bioc, update = FALSE, ask = FALSE)
}

# snpReady (marker and sample filtering in step 1). Taken from CRAN when
# available, otherwise from the CRAN archive.
if (!requireNamespace("snpReady", quietly = TRUE)) {
  try(install.packages("snpReady"), silent = TRUE)
  if (!requireNamespace("snpReady", quietly = TRUE)) {
    remotes::install_version("snpReady", version = "0.9.6")
  }
}

all_packages <- c(cran_packages, bioc_packages, "snpReady")
ok <- vapply(all_packages, requireNamespace, logical(1), quietly = TRUE)
if (all(ok)) {
  message("All packages are installed.")
} else {
  message("Still missing: ", paste(all_packages[!ok], collapse = ", "))
}
