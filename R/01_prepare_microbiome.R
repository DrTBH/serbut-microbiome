# -----------------------------------------------------------------------------
# 01_prepare_microbiome.R
# Build the model input: week-6 genus relative abundances for each ApoE-/-
# mouse, joined to that mouse's pathology readouts and treatment group.
#
# Output: results/tables/genus_relative_abundance_week6.csv
#         results/tables/model_input.csv
# -----------------------------------------------------------------------------

source(file.path("R", "00_setup.R"))

# ---- 1. Load the processed 16S data (dada2 ASVs, RDP taxonomy) ---------------
ps <- readRDS(PATHS$phyloseq)

# ApoE-/- mice only (prune_samples with a logical vector avoids subset_samples'
# scoping quirks when scripts are sourced)
is_apoe <- phyloseq::sample_data(ps)$mouse.strain != PARAMS$exclude_strain
ps <- phyloseq::prune_samples(is_apoe %in% TRUE, ps)

# Sample IDs look like "D10": the letter is the time point, the number the mouse
sam <- phyloseq::sample_data(ps)
sam$timepoint <- gsub("[0-9]+", "", sam$sampleid)
phyloseq::sample_data(ps) <- sam

# ---- 2. Agglomerate to genus and drop rare genera ----------------------------
ps_genus <- phyloseq::tax_glom(ps, "Genus", NArm = TRUE)
ps_genus <- phyloseq::filter_taxa(
  ps_genus,
  function(x) sum(x > 0) > (PARAMS$min_prevalence * length(x)),
  prune = TRUE
)

# ---- 3. Week 6 only, rarefied to even depth, then relative abundance (%) -----
is_wk6 <- phyloseq::sample_data(ps_genus)$timepoint == PARAMS$timepoint
ps_wk6 <- phyloseq::prune_samples(is_wk6 %in% TRUE, ps_genus)

set.seed(PARAMS$rarefy_seed)
ps_wk6_rare <- phyloseq::rarefy_even_depth(ps_wk6)

ps_rel <- phyloseq::transform_sample_counts(ps_wk6_rare, function(x) x / sum(x) * 100)
phyloseq::taxa_names(ps_rel) <- as.character(phyloseq::tax_table(ps_rel)[, "Genus"])

abund <- as(phyloseq::otu_table(ps_rel), "matrix")
if (phyloseq::taxa_are_rows(ps_rel)) abund <- t(abund)
abundance_rel <- data.frame(abund)   # one row per sample, one column per genus

# Mouse number from the sample name, e.g. "MMF.16S.351_D10" -> 10
abundance_rel$row_ID <- as.numeric(
  gsub(".*MMF\\.16S\\.351_D(\\d+).*", "\\1", rownames(abundance_rel))
)
rownames(abundance_rel) <- NULL

write_csv(abundance_rel, file.path(PATHS$tables, "genus_relative_abundance_week6.csv"))

# ---- 4. Join pathology and treatment group by mouse ---------------------------
pathology <- read_csv(PATHS$pathology, show_col_types = FALSE)
names(pathology) <- trimws(names(pathology))   # headers have trailing spaces

model_input <- as_tibble(abundance_rel) %>%
  left_join(pathology, by = c("row_ID" = "Mouse Number")) %>%
  drop_na()                                     # mice with every readout measured

# Remove genera that are zero in every remaining mouse, then near-zero-variance
# predictors (caret::nearZeroVar)
model_input <- model_input[, colSums(model_input != 0) > 0]
nzv <- caret::nearZeroVar(model_input)
if (length(nzv) > 0) model_input <- model_input[, -nzv]

write_csv(model_input, file.path(PATHS$tables, "model_input.csv"))

message("Model input: ", nrow(model_input), " mice x ",
        ncol(model_input) - 1 - length(PATHOLOGY_VARS) - length(TREATMENT_VARS),
        " genera. Saved to ", file.path(PATHS$tables, "model_input.csv"))
