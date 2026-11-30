# -----------------------------------------------------------------------------
# 03_plot_rho.R
# Dot plots of Rho for every pathology readout x genus (Supplemental Figures
# 7A, 8A and 9A). Dot size = |Rho|; green = positive, pink = negative.
# Non-significant associations (P >= 0.025) have Rho = 0 and show as blank.
#
# Output: results/figures/*.png (600 dpi) and *.svg
# -----------------------------------------------------------------------------

source(file.path("R", "00_setup.R"))

plot_rho <- function(df, title) {
  df <- df %>% mutate(Pathology = factor(Pathology), Variable = factor(Variable))
  ggplot(df, aes(x = Pathology, y = Variable)) +
    geom_point(aes(size = abs(rho), color = rho)) +
    scale_size_continuous(range = c(1, 5)) +
    scale_colour_gradientn(colours = RColorBrewer::brewer.pal(11, "PiYG"), guide = "legend") +
    labs(title = title, x = "Pathology", y = "Variable") +
    theme(axis.text.x  = element_text(angle = 45, hjust = 1, vjust = 1, size = 7),
          axis.text.y  = element_text(size = 10),
          axis.title.x = element_blank())
}

save_plot <- function(plot, name, width = 8.5, height = 11, dpi = 600) {
  ggsave(file.path(PATHS$figures, paste0(name, ".png")), plot,
         width = width, height = height, dpi = dpi)
  ggsave(file.path(PATHS$figures, paste0(name, ".svg")), plot,
         width = width, height = height, device = svglite::svglite)
  message("Saved ", file.path(PATHS$figures, name), " (.png, .svg)")
}

figures <- list(
  suppfig7A_seryl_rho    = list(file = "rho_seryl.csv",    title = "Seryl Rho Coefficient"),
  suppfig8A_genus_rho    = list(file = "rho_genus.csv",    title = "Genus Variable Rho Coefficient"),
  suppfig9A_butyrate_rho = list(file = "rho_butyrate.csv", title = "Butyrate Rho Coefficient")
)

for (name in names(figures)) {
  df <- read_csv(file.path(PATHS$tables, figures[[name]]$file), show_col_types = FALSE)
  save_plot(plot_rho(df, figures[[name]]$title), name)
}
