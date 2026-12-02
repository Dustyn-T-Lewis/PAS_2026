# Supplementary Figure 4, supporting Figure 3: the leading-edge proteins of every Figure 1 and
# Figure 2 row, one A4 page per figure's share of rows, the legend on the first page and each later
# page marked as continued (03_Figures/supplementary_legends.txt); its panel's table goes
# to Supplementary Table 3.
source(here::here("00_Setup", "Shared_functions", "helpers.R"))

panels <- run_panels("Supplementary_Figure_4")
enr <- readRDS(output_path("02_Statistics", "03_Enrichment", "enrichment.rds"))
sens <- readRDS(output_path("02_Statistics", "05_Sensitivity", "sensitivity.rds"))
fit <- readRDS(output_path("02_Statistics", "01_Fit", "fit.rds"))
pages <- panels$A_leading_edge$figure
on_pages <- \(figure) paste(which(pages == figure), collapse = " and ")
legends <- page_legends("Supplementary_Figure_4", pages = length(pages), values = list(
  figure_1_pages = on_pages("Figure 1"), figure_2_pages = on_pages("Figure 2"),
  max_proteins = LE_MAX_PROTEINS, clip = LE_CLIP, per_group = max(table(fit$targets$group)),
  fibre_df = enr$fibre_df, figure_3_rows = nrow(figure_3_rows(contrast_rows(enr, sens))),
  fibre_r = FIBRE_R, alpha = ALPHA
))
save_supplement(panels$A_leading_edge$plot, legends, "Supplementary_Figure_4")
write_figure_table(panels, "Supplementary_Figure_4")
