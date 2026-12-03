# Supplementary Figure 3, supporting Figure 2: the full trait pathway grid on one A4 page with its
# legend (03_Figures/supplementary_legends.txt). Figure_2.R runs this script and puts the panel's
# table in Supplementary Table 2.
source(here::here("00_Setup", "Shared_functions", "figures.R"))

panels <- run_panels("Supplementary_Figure_3")
enr <- readRDS(output_path("02_Statistics", "03_Enrichment", "enrichment.rds"))
fit <- readRDS(output_path("02_Statistics", "01_Fit", "fit.rds"))
legend <- figure_legend("Supplementary_Figure_3", values = list(
  alpha = ALPHA, fibre_df = enr$fibre_df, rows_per_sex = panels$A_trait_pathways$rows_per_sex,
  mice_per_sex = max(table(fit$targets$sex))
))
save_supplement(panels$A_trait_pathways$plot, page_legends(legend), "Supplementary_Figure_3")
invisible(panels)
