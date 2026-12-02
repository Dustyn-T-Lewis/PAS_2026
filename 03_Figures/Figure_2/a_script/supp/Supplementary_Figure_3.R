# Supplementary Figure 3, supporting Figure 2: the full trait pathway grid on one A4 page with its
# legend (03_Figures/supplementary_legends.txt); its panel's table goes to Supplementary Table 2.
source(here::here("00_Setup", "Shared_functions", "helpers.R"))

panels <- run_panels("Supplementary_Figure_3")
enr <- readRDS(output_path("02_Statistics", "03_Enrichment", "enrichment.rds"))
fit <- readRDS(output_path("02_Statistics", "01_Fit", "fit.rds"))
legends <- page_legends("Supplementary_Figure_3", values = list(
  alpha = ALPHA, fibre_df = enr$fibre_df, rows_per_sex = panels$A_trait_pathways$rows_per_sex,
  mice_per_sex = max(table(fit$targets$sex))
))
save_supplement(panels$A_trait_pathways$plot, legends, "Supplementary_Figure_3")
write_figure_table(panels, "Supplementary_Figure_3")
