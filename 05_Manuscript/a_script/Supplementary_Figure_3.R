# Supplementary Figure 3, supporting Figure 2: the full trait pathway grid on one A4 page with its
# legend (05_Manuscript/supplementary_legends.txt), and its workbook.
source(here::here("00_Setup", "Shared_functions", "helpers.R"))

panels <- run_panels("Supplementary_Figure_3", "a_trait_pathways")
enr <- readRDS(output_path("02_Statistics", "03_Enrichment", "enrichment.rds"))
fit <- readRDS(output_path("02_Statistics", "01_Fit", "fit.rds"))
legends <- page_legends("Supplementary_Figure_3", values = list(
  alpha = ALPHA, fibre_df = enr$fibre_df, rows_per_sex = panels$a_trait_pathways$rows_per_sex,
  mice_per_sex = max(table(fit$targets$sex))
))
save_supplement(panels$a_trait_pathways$plot, legends, "Supplementary_Figure_3")
write_figure_workbook(panels, "Supplementary_Figure_3")
