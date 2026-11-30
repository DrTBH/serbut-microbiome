# Run the full analysis from the repository root:
#   source("R/run_all.R")
# Takes a minute or two. Outputs go to results/tables and results/figures.

source(file.path("R", "01_prepare_microbiome.R"))
source(file.path("R", "02_regression.R"))
source(file.path("R", "03_plot_rho.R"))

writeLines(capture.output(sessionInfo()), file.path("results", "sessionInfo.txt"))
message("Done. Compare results/tables with results/published to check the rerun.")
