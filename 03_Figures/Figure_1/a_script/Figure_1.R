# Figure 1, pathways shifted by PAS. Panel A: the contrast grid, with each row's fibre r, model
# B/C FDR and leading-edge share to its left and its name to its right. Panel B: the same rows at
# each trait within each sex. Count bars sit under both grids on one scale and the keys under
# those; its legend (03_Figures/figure_legends.txt). Then Supplementary Figures 1 and 2, and
# Supplementary Table 1 with their panels' tables, every protein in the three comparison contrasts
# and every contrast fgsea behind them.
source(here::here("00_Setup", "Shared_functions", "figures.R"))
source(here::here("00_Setup", "Shared_functions", "tables.R"))

panels <- run_panels("Figure_1")
fit <- readRDS(output_path("02_Statistics", "01_Fit", "fit.rds"))
enr <- readRDS(output_path("02_Statistics", "03_Enrichment", "enrichment.rds"))
a <- panels$A_pathways$plot
b <- panels$B_traits$plot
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
figure <- wrap_plots(
  S = a$side + no_key, E = free(a$edges, type = "space", side = "b"),
  G = grids$a + no_key, T = grids$b + no_key,
  A = free(a$bars + no_key, type = "space", side = "l"), B = b$bars + no_key, K = keys,
  design = "SEGT\n##AB\nKKKK", widths = c(3.6, 3.4, columns(a$grid), columns(b$grid)),
  heights = c(panels$A_pathways$rows * 4.8, 28, 12)
)
save_figure(figure, "Figure_1", 240, 225)
figure_legend("Figure_1", values = list(
  alpha = ALPHA, mice = nrow(fit$targets), fibre_df = enr$fibre_df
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
