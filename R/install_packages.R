# One-time setup: installs the packages the analysis needs.
#   source("R/install_packages.R")

cran <- c("caret", "dplyr", "tidyr", "readr", "ggplot2", "RColorBrewer", "svglite")
to_install <- cran[!vapply(cran, requireNamespace, logical(1), quietly = TRUE)]
if (length(to_install) > 0) install.packages(to_install)

if (!requireNamespace("phyloseq", quietly = TRUE)) {
  if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
  BiocManager::install("phyloseq")
}
message("All packages installed.")
