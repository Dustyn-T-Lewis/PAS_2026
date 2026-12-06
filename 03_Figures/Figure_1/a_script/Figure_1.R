# Figure 1, pathways shifted by PAS: panel A laid out as HRvLR's Figure 3 C and D, the side
# columns and row labels left of the grid, the leading-edge bars right of it and the count bars
# under it, the keys in the space under the row labels; its legend (03_Figures/figure_legends.txt).
# Then Supplementary Figures 1 and 2, and Supplementary Table 1 with their panels' tables, every
# protein in the three comparison contrasts and every contrast fgsea behind them.
source(here::here("00_Setup", "Shared_functions", "figures.R"))
source(here::here("00_Setup", "Shared_functions", "tables.R"))

panels <- run_panels("Figure_1")
fit <- readRDS(output_path("02_Statistics", "01_Fit", "fit.rds"))
enr <- readRDS(output_path("02_Statistics", "03_Enrichment", "enrichment.rds"))
parts <- panels$A_pathways$plot
no_key <- theme(legend.position = "none")
horizontal <- \(name) guide_colourbar(title = name, barwidth = unit(14, "mm"))
# Left-aligned, so the count bars' axis keeps clear of them.
keys <- wrap_plots(
  key_rows(
    parts$grid + guides(
      fill = "none", shape = "none",
      size = guide_legend(nrow = 1, override.aes = list(fill = "grey65"))
    ),
    parts$grid + guides(size = "none", shape = "none", fill = horizontal("NES")),
    parts$side + guides(fill = horizontal("Absolute fibre r")),
    parts$grid + guides(size = "none", fill = "none"),
    parts$bars + guides(fill = guide_legend(nrow = 2))
  ),
  plot_spacer(),
  widths = c(1, 0.3)
) &
  theme(plot.background = element_blank())
columns <- nrow(parts$grid$data |> distinct(column))
figure <- wrap_plots(
  S = parts$side + no_key, G = parts$grid + no_key,
  E = free(parts$edges, type = "space", side = "b"),
  K = keys, B = free(parts$bars + no_key, type = "space", side = "l"),
  design = "SGE\nKB#", widths = c(2.6, columns, 2.6),
  heights = c(panels$A_pathways$rows * 5.2, 30)
)
save_figure(figure, "Figure_1", 240, 205)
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
