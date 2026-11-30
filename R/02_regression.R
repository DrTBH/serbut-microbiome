# -----------------------------------------------------------------------------
# 02_regression.R
# Sequential multiple linear regression (JCI Insight 2025, Supplemental Methods).
#
# For every pathology readout Y and every genus G, fit
#     Y ~ Butyrate + Seryl + G
# so each term is tested after partialling out the other two. Coefficients are
# kept when P < 0.025 and converted to a unitless Rho:
#     Rho = beta_x * sd(x) / sd(Y)
#
# Output (results/tables/):
#   regression_all_terms.csv   every coefficient from every model
#   rho_seryl.csv              Seryl terms    -> Supplemental Figure 7A
#   rho_genus.csv              genus terms    -> Supplemental Figure 8A
#   rho_butyrate.csv           Butyrate terms -> Supplemental Figure 9A
# -----------------------------------------------------------------------------

source(file.path("R", "00_setup.R"))

model_input <- read_csv(file.path(PATHS$tables, "model_input.csv"), show_col_types = FALSE)
joined_df <- data.frame(model_input, check.names = FALSE) %>% select(-row_ID)

pathology_vars <- intersect(PATHOLOGY_VARS, names(joined_df))
if (length(pathology_vars) < length(PATHOLOGY_VARS)) {
  warning("Not found in model input: ",
          paste(setdiff(PATHOLOGY_VARS, pathology_vars), collapse = ", "))
}
genera <- setdiff(names(joined_df), c(TREATMENT_VARS, pathology_vars))

# ---- 1. Fit one model per pathology x genus ----------------------------------
fit_one <- function(y, genus) {
  f <- as.formula(paste0("`", y, "` ~ Butyrate + Seryl + `", genus, "`"))
  model <- lm(f, data = joined_df, na.action = na.exclude)
  co <- summary(model)$coefficients
  term_type <- ifelse(rownames(co) == "(Intercept)", "Intercept",
               ifelse(rownames(co) %in% TREATMENT_VARS, rownames(co), "Genus"))
  data.frame(
    Pathology    = y,
    Variable     = genus,
    Term         = term_type,
    Coefficients = co[, "Estimate"],
    P_Values     = co[, "Pr(>|t|)"],
    # BH adjustment across the coefficients of this model, as in the original script
    FDR          = p.adjust(co[, "Pr(>|t|)"], method = "BH"),
    row.names    = NULL,
    check.names  = FALSE
  )
}

regression_results <- do.call(rbind, lapply(pathology_vars, function(y) {
  do.call(rbind, lapply(genera, function(g) fit_one(y, g)))
}))
message(length(pathology_vars) * length(genera), " models fit (",
        length(pathology_vars), " readouts x ", length(genera), " genera).")

write_csv(regression_results, file.path(PATHS$tables, "regression_all_terms.csv"))

# ---- 2. Drop genera with no association in any model -------------------------
# A genus is dropped when none of its models (any readout) has a non-intercept
# term with P <= 0.025. In the published run this removed Massiliimalia.
keep <- regression_results %>%
  filter(Term != "Intercept") %>%
  group_by(Variable) %>%
  summarise(any_sig = any(P_Values <= PARAMS$p_threshold), .groups = "drop") %>%
  filter(any_sig) %>%
  pull(Variable)
dropped <- setdiff(genera, keep)
if (length(dropped) > 0) message("Genera with no association, removed: ",
                                 paste(dropped, collapse = ", "))
regression_results <- filter(regression_results, Variable %in% keep)

# ---- 3. Significance filter and Rho ------------------------------------------
sds <- vapply(joined_df, sd, numeric(1), na.rm = TRUE)

term_table <- function(term) {
  rows <- regression_results %>% filter(Term == term)
  predictor_sd <- if (term == "Genus") sds[rows$Variable] else sds[[term]]
  rows %>%
    mutate(
      filtered_coeff     = ifelse(P_Values < PARAMS$p_threshold, Coefficients, 0),
      filtered_coeff_FDR = ifelse(FDR < PARAMS$fdr_threshold, Coefficients, 0),
      adj_P              = p.adjust(P_Values, method = "BH"),  # BH across all tests of this term
      rho                = filtered_coeff * predictor_sd / sds[Pathology]
    ) %>%
    tidyr::complete(Pathology = unique(regression_results$Pathology),
                    Variable  = unique(regression_results$Variable))
}

rho_tables <- list(seryl = term_table("Seryl"),
                   genus = term_table("Genus"),
                   butyrate = term_table("Butyrate"))

for (nm in names(rho_tables)) {
  out <- file.path(PATHS$tables, paste0("rho_", nm, ".csv"))
  write_csv(rho_tables[[nm]], out)
  message("Saved ", out, " (", sum(rho_tables[[nm]]$rho != 0, na.rm = TRUE),
          " significant associations)")
}
