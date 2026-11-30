# -----------------------------------------------------------------------------
# 00_setup.R
# Shared settings for the SerBut 16S analysis: packages, file paths and the
# analysis parameters reported in the paper. Sourced by the other scripts.
#
# Run every script from the repository root. Opening serbut-microbiome.Rproj in
# RStudio sets that up automatically.
# -----------------------------------------------------------------------------

if (!file.exists(file.path("R", "00_setup.R"))) {
  stop("Run this from the repository root (open serbut-microbiome.Rproj in RStudio).",
       call. = FALSE)
}

packages <- c("phyloseq", "caret", "dplyr", "tidyr", "readr",
              "ggplot2", "RColorBrewer", "svglite")
missing_pkgs <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs) > 0) {
  stop("Missing packages: ", paste(missing_pkgs, collapse = ", "),
       "\nRun source('R/install_packages.R') first.", call. = FALSE)
}

suppressPackageStartupMessages({
  library(phyloseq)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(ggplot2)
})

# ---- Input and output locations ---------------------------------------------
PATHS <- list(
  phyloseq   = file.path("data", "16S", "MMF.16S.351_TarynBeckman.finalPhy_rdp.rds"),
  pathology  = file.path("data", "pathology", "pathology_by_mouse.csv"),
  tables     = file.path("results", "tables"),
  figures    = file.path("results", "figures")
)
dir.create(PATHS$tables, recursive = TRUE, showWarnings = FALSE)
dir.create(PATHS$figures, recursive = TRUE, showWarnings = FALSE)

# ---- Analysis parameters (as reported in the JCI Insight supplement) ---------
PARAMS <- list(
  exclude_strain   = "B6",     # keep ApoE-/- mice only (B6 mice were a normal-diet reference)
  timepoint        = "D",      # sample time point D = week 6 of high-fat diet
  min_prevalence   = 0.10,     # drop genera present in < 10% of samples
  rarefy_seed      = 789,      # seed for rarefy_even_depth(), for reproducibility
  p_threshold      = 0.025,    # "Associations were included as significant at P < 0.025"
  fdr_threshold    = 0.05      # FDR shown alongside, as in the figure legends
)

# Pathology readouts used as response variables (columns of pathology_by_mouse.csv)
PATHOLOGY_VARS <- c("Plaque % Heart", "CD45 Count", "CD11b+CCR2+ count",
                    "CD11c+ MHCIIhi Count", "LDL-C/Chol", "HDL-C/Chol", "Chol", "Trig")

# Treatment indicators: Water = 0/0, sodium butyrate = 1/0, SerBut = 1/1
TREATMENT_VARS <- c("Butyrate", "Seryl")
