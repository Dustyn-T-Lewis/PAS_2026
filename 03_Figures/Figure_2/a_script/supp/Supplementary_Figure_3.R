# Supplementary Figure 3, supporting Figure 2: the full trait pathway grid on one A4 page with its
# legend (03_Figures/supplementary_legends.txt). Figure_2.R runs this script and puts the panel's
# table in Supplementary Table 2.
source(here::here("00_Setup", "Shared_functions", "figures.R"))

panels <- run_panels("Supplementary_Figure_3")
enr <- readRDS(output_path("02_Statistics", "03_Enrichment", "enrichment.rds"))
fit <- readRDS(output_path("02_Statistics", "01_Fit", "fit.rds"))
legend <- legend_of("Supplementary_Figure_3", values = list(
  alpha = ALPHA, fibre_df = enr$fibre_df, rows_per_sex = panels$A_trait_pathways$rows_per_sex,
  mice_per_sex = max(table(fit$targets$sex))
))
# Laid out as Figure 2: the fibre r column and row labels left of the grid, the keys under it.
parts <- panels$A_trait_pathways$plot
no_key <- theme(legend.position = "none")
horizontal <- \(name) guide_colourbar(title = name, barwidth = unit(14, "mm"))
keys <- key_rows(
  list(
    parts$grid + guides(
      fill = "none", shape = "none",
      size = guide_legend(nrow = 1, override.aes = list(fill = "grey65"))
    ),
    parts$grid + guides(size = "none", fill = "none")
  ),
  list(
    parts$grid + guides(size = "none", shape = "none", fill = horizontal("NES")),
    parts$side + guides(fill = horizontal("Absolute fibre r"))
  )
)
columns <- nrow(distinct(parts$grid$data, column))
figure <- wrap_plots(
  S = parts$side + no_key, G = parts$grid + no_key, K = keys,
  design = "SG\nKK", widths = c(1.3, columns), heights = c(1, 0.05)
)
save_figure(figure, "Supplementary_Figure_3", 178, page_height(legend), legend)
invisible(panels)
