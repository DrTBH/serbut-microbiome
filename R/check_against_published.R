# -----------------------------------------------------------------------------
# check_against_published.R
# Compares a fresh run (results/tables) with the original analysis outputs
# (results/published) and reports whether they match.
#
#   source("R/run_all.R")                  # first, to create results/tables
#   source("R/check_against_published.R")
#
# Run by GitHub Actions on every change (.github/workflows/reproduce.yml).
# -----------------------------------------------------------------------------

source(file.path("R", "00_setup.R"))

TOL <- 1e-6          # numerical tolerance for "identical"
lines_out <- character()
say <- function(...) {
  msg <- paste0(...)
  cat(msg, "\n")
  lines_out <<- c(lines_out, msg)
}
all_ok <- TRUE

published <- function(f) file.path("results", "published", f)
rerun     <- function(f) file.path(PATHS$tables, f)

say("## Rerun vs. published results")
say("")

# ---- 1. Model input: genus abundances + pathology per mouse -------------------
new <- read_csv(rerun("model_input.csv"), show_col_types = FALSE)
old <- read_csv(published("model_input_2025-02-15.csv"), show_col_types = FALSE)
names(new) <- trimws(names(new)); names(old) <- trimws(names(old))

only_new <- setdiff(names(new), names(old))
only_old <- setdiff(names(old), names(new))
same_mice <- setequal(new$row_ID, old$row_ID)
common <- setdiff(intersect(names(new), names(old)), "row_ID")

m <- merge(new[c("row_ID", common)], old[c("row_ID", common)],
           by = "row_ID", suffixes = c(".new", ".old"))
col_diff <- vapply(common, function(cl) {
  max(abs(m[[paste0(cl, ".new")]] - m[[paste0(cl, ".old")]]), na.rm = TRUE)
}, numeric(1))

input_ok <- same_mice && length(only_new) == 0 && length(only_old) == 0 && all(col_diff < TOL)
all_ok <- all_ok && input_ok
say("**Model input** ", if (input_ok) "PASS" else "DIFFERENT")
say("- Mice: ", nrow(new), " rerun vs ", nrow(old), " published", if (same_mice) " (same mice)" else " (different mice)")
say("- Columns: ", ncol(new), " rerun vs ", ncol(old), " published")
if (length(only_new)) say("- Only in rerun: ", paste(only_new, collapse = ", "))
if (length(only_old)) say("- Only in published: ", paste(only_old, collapse = ", "))
say("- Largest difference in any value: ", signif(max(col_diff), 3))
if (any(col_diff >= TOL)) {
  say("- Columns that differ: ", paste(names(col_diff)[col_diff >= TOL], collapse = ", "))
}
say("")

# ---- 2. Regression terms: Seryl (Fig. S7A) and genus (Fig. S8A) ---------------
compare_terms <- function(new_file, old_file, label, expected_extra = character()) {
  new <- read_csv(rerun(new_file), show_col_types = FALSE) %>%
    filter(!is.na(Term)) %>%
    select(Pathology, Variable, Coefficients, P_Values)
  old <- read_csv(published(old_file), show_col_types = FALSE) %>%
    select(Pathology, Variable, Coefficients, P_Values)

  j <- inner_join(new, old, by = c("Pathology", "Variable"), suffix = c("_new", "_old"))
  extra   <- setdiff(unique(new$Variable), unique(old$Variable))
  missing <- setdiff(unique(old$Variable), unique(new$Variable))
  d_coef  <- max(abs(j$Coefficients_new - j$Coefficients_old) / pmax(1, abs(j$Coefficients_old)))
  d_p     <- max(abs(j$P_Values_new - j$P_Values_old))
  sig_new <- j$P_Values_new < PARAMS$p_threshold
  sig_old <- j$P_Values_old < PARAMS$p_threshold

  ok <- d_coef < TOL && d_p < TOL && length(missing) == 0 && all(extra %in% expected_extra)
  say("**", label, "** ", if (ok) "PASS" else "DIFFERENT")
  say("- Rows compared: ", nrow(j), " (rerun ", nrow(new), ", published ", nrow(old), ")")
  say("- Largest coefficient difference (relative): ", signif(d_coef, 3))
  say("- Largest p-value difference: ", signif(d_p, 3))
  say("- Significant at P < ", PARAMS$p_threshold, ": ", sum(sig_new), " rerun vs ",
      sum(sig_old), " published; ", sum(sig_new != sig_old), " calls differ")
  if (length(extra)) say("- Genera only in rerun: ", paste(extra, collapse = ", "),
                         if (all(extra %in% expected_extra)) " (expected; see README)" else "")
  if (length(missing)) say("- Genera only in published: ", paste(missing, collapse = ", "))
  say("")
  ok
}

all_ok <- compare_terms("rho_seryl.csv", "seryl_rows_p_adjust_2025-03-31.csv",
                        "Seryl terms (Supplemental Figure 7A)") && all_ok
all_ok <- compare_terms("rho_genus.csv", "genus_rows_p_adjust_2025-03-31.csv",
                        "Genus terms (Supplemental Figure 8A)",
                        expected_extra = "Lachnotalea") && all_ok

# ---- 3. Figures were produced -------------------------------------------------
figs <- c("suppfig7A_seryl_rho", "suppfig8A_genus_rho", "suppfig9A_butyrate_rho")
fig_files <- file.path(PATHS$figures, paste0(rep(figs, each = 2), c(".png", ".svg")))
figs_ok <- all(file.exists(fig_files))
all_ok <- all_ok && figs_ok
say("**Figures** ", if (figs_ok) "PASS" else "MISSING", ": ",
    sum(file.exists(fig_files)), " of ", length(fig_files), " files written")
say("")
say(if (all_ok) "### Result: the rerun reproduces the published analysis."
    else "### Result: the rerun differs from the published analysis (details above).")

# Show the report on the GitHub Actions run page
summary_file <- Sys.getenv("GITHUB_STEP_SUMMARY")
if (nzchar(summary_file)) write(lines_out, summary_file, append = TRUE)

if (!all_ok && !interactive()) quit(status = 1)
