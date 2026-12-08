# Figure 1, the pathways PAS shifts (A) and the pathways that track each trait (B). Each panel is
# a grid with its row names on the left and, on its right, each row's fibre r, its model B/C FDR
# (A only) and its leading-edge share. Count bars sit under both grids on one scale and the keys
# under those; its legend (03_Figures/figure_legends.txt). Then Supplementary Figures 1 and 2,
# and Supplementary Table 1 with their panels' tables, every protein in the three comparison
# contrasts and every contrast fgsea behind them.
source(here::here("00_Setup", "Shared_functions", "figures.R"))
source(here::here("00_Setup", "Shared_functions", "tables.R"))

panels <- run_panels("Figure_1")
fit <- readRDS(output_path("02_Statistics", "01_Fit", "fit.rds"))
enr <- readRDS(output_path("02_Statistics", "03_Enrichment", "enrichment.rds"))
a <- panels$A_pathways$plot
b <- panels$B_trait_pathways$plot
grids <- letter_titles(list(a = a$grid, b = b$grid))
no_key <- theme(legend.position = "none")
horizontal <- \(name) guide_colourbar(title = name, barwidth = unit(14, "mm"))
keys <- key_rows(
  list(
    a$grid + guides(
      fill = "none", shape = "none",
      size = guide_legend(nrow = 1, override.aes = list(fill = "grey65"))
    ),
    a$grid + guides(size = "none", fill = "none"),
    a$grid + guides(size = "none", shape = "none", fill = horizontal("NES")),
    a$side + guides(fill = horizontal("Absolute fibre r"))
  ),
  b$bars + guides(fill = guide_legend(nrow = 1))
)
columns <- \(grid) nrow(distinct(grid$data, column))
beside <- \(panel) free(panel$edges, type = "space", side = "b")
figure <- wrap_plots(
  G = grids$a + no_key, S = a$side + no_key, E = beside(a),
  H = grids$b + no_key, T = b$side + no_key, F = beside(b),
  A = a$bars + no_key, B = b$bars + no_key, K = keys,
  design = "GSEHTF\nA##B##\nKKKKKK",
  widths = c(columns(a$grid), 4.6, 4.4, columns(b$grid), 2.3, 4.4),
  heights = c(max(panels$A_pathways$rows, panels$B_trait_pathways$rows) * 4.8, 28, 12)
)
save_figure(figure, "Figure_1", 240, 225)
figure_legend("Figure_1", values = list(
  alpha = ALPHA, mice = nrow(fit$targets), fibre_df = enr$fibre_df,
  rows_per_sex = panels$B_trait_pathways$rows_per_sex
))
write_figure_table(c(list(Figure_1 = panels), run_supplements("Figure_1")),
  full = list(
    protein_contrasts = filter(fit$protein_contrasts, contrast %in% COMPARISON_CONTRASTS),
    contrast_fgsea = enr$results
  ),
  holds = c(
    protein_contrasts = paste(
      "Every protein in the three comparison contrasts, full proteome and MitoCarta (01_Fit)."
    ),
    contrast_fgsea = paste(
      "Every fgsea set in every contrast, full proteome and MitoCarta (03_Enrichment)."
    )
  )
)
