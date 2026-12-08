# Figure 1, the pathways PAS shifts (A) and the pathways that track each trait (B): two dot grids
# with their row names on the left, count bars under each on one scale, and the keys stacked in
# the space left of the bars, under the names; its legend (03_Figures/figure_legends.txt). Then
# Supplementary Figures 1 and 2, and Supplementary Table 1 with their panels' tables, every
# protein in the three comparison contrasts and every contrast fgsea behind them.
source(here::here("00_Setup", "Shared_functions", "figures.R"))
source(here::here("00_Setup", "Shared_functions", "tables.R"))

panels <- run_panels("Figure_1")
fit <- readRDS(output_path("02_Statistics", "01_Fit", "fit.rds"))
enr <- readRDS(output_path("02_Statistics", "03_Enrichment", "enrichment.rds"))
a <- panels$A_pathways$plot
b <- panels$B_trait_pathways$plot
grids <- letter_titles(list(a = a$grid, b = b$grid))
no_key <- theme(legend.position = "none")
# The bars' axis titles keep to their axes, not to the grids' row names above them.
bars <- \(panel) free(panel$bars + no_key, type = "label", side = "l")
size_key <- guide_legend(nrow = 2, override.aes = list(fill = "grey65"))
keys_a <- key_rows(
  a$grid + guides(fill = "none", shape = "none", size = size_key),
  a$grid + guides(size = "none", fill = "none"),
  a$grid + guides(
    size = "none", shape = "none",
    fill = guide_colourbar(title = "NES", barwidth = unit(14, "mm"))
  )
)
keys_b <- key_rows(b$bars + guides(fill = guide_legend(ncol = 2)), title = "top")
clear <- theme(plot.background = element_blank())
columns <- \(grid) nrow(distinct(grid$data, column))
grid_and_bars <- wrap_plots(
  G = grids$a + no_key, H = grids$b + no_key, A = bars(a), B = bars(b),
  design = "GH\nAB", widths = c(columns(a$grid), columns(b$grid)),
  heights = c(max(panels$A_pathways$rows, panels$B_trait_pathways$rows) * 4.8, 28)
)
# The keys go under each grid's row names, left of its bars, as fractions of the whole figure.
figure <- wrap_elements(full = grid_and_bars) +
  inset_element(keys_a & clear, left = 0.01, bottom = 0.03, right = 0.22, top = 0.2) +
  inset_element(keys_b & clear, left = 0.41, bottom = 0.03, right = 0.59, top = 0.2)
save_figure(figure, "Figure_1", 200, 215)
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
