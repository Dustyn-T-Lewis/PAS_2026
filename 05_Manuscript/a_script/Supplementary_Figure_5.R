# Supplementary Figure 5, exploratory: protein complexes and MitoCarta pathways by singscore, on
# one A4 page with its legend (05_Manuscript/supplementary_legends.txt), and its workbook.
source(here::here("00_Setup", "Shared_functions", "helpers.R"))

panels <- run_panels("Supplementary_Figure_5", "a_complexes")
fit <- readRDS(output_path("02_Statistics", "01_Fit", "fit.rds"))
legends <- page_legends("Supplementary_Figure_5", values = list(
  alpha = ALPHA, per_group = max(table(fit$targets$group))
))
save_supplement(panels$a_complexes$plot, legends, "Supplementary_Figure_5",
  figure_mm = panels$a_complexes$height_mm
)
write_figure_workbook(panels, "Supplementary_Figure_5")
