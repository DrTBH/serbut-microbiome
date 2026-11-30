# Published outputs

Outputs from the original analysis, kept so a rerun can be checked against them.

| File | What it is |
|---|---|
| `model_input_2025-02-15.csv` | Model input: week-6 genus relative abundance (%) per mouse, joined to pathology and treatment (24 mice, 74 genera) |
| `seryl_rows_p_adjust_2025-03-31.csv` | Seryl terms from every model; the values behind Supplemental Figure 7A |
| `genus_rows_p_adjust_2025-03-31.csv` | Genus terms from every model; the values behind Supplemental Figure 8A (missing *Lachnotalea*; see the main README) |

Columns: `Coefficients` (β), `P_Values`, `FDR` (Benjamini–Hochberg across the terms of each model), `filtered_coeff` (β if P < 0.025, else 0), `filtered_coeff_FDR` (β if FDR < 0.05, else 0) and `adj_P` (Benjamini–Hochberg across all tests of that term).

The Butyrate-term table from that run was not saved, so Supplemental Figure 9A has no matching file here. `R/run_all.R` regenerates it as `results/tables/rho_butyrate.csv`.
