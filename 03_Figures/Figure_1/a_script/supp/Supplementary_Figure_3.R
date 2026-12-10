# Supplementary Figure 3, supporting Figure 1 panel B: the full trait pathway grid on one A4 page
# with its legend (03_Figures/supplementary_legends.txt). Figure_1.R runs this script and puts the
# panel's table in Supplementary Table 1.
source(here::here("00_Setup", "Shared_functions", "figures.R"))

panels <- run_panels("Supplementary_Figure_3")
fit <- readRDS(output_path("02_Statistics", "01_Fit", "fit.rds"))
legend <- legend_of("Supplementary_Figure_3", values = list(
  alpha = ALPHA, rows_each_way = panels$A_trait_pathways$rows_each_way,
  mice_per_sex = max(table(fit$targets$sex))
))
save_figure(
  panels$A_trait_pathways$plot, "Supplementary_Figure_3", 178, page_height(legend), legend
)
invisible(panels)
