# Supplementary Figure 4, supporting Figure 3: the leading-edge proteins of the Figure 1 rows that
# Figure 3 does not draw and of every Figure 2 row, one A4 page per figure's share of rows, the
# legend on the first page and each later page marked as continued
# (03_Figures/supplementary_legends.txt). Figure_3.R runs this script and puts its proteins in
# Supplementary Table 3.
source(here::here("00_Setup", "Shared_functions", "figures.R"))

panels <- run_panels("Supplementary_Figure_4")
panel <- panels$A_leading_edge
enr <- readRDS(output_path("02_Statistics", "03_Enrichment", "enrichment.rds"))
sens <- readRDS(output_path("02_Statistics", "05_Sensitivity", "sensitivity.rds"))
fit <- readRDS(output_path("02_Statistics", "01_Fit", "fit.rds"))
on_pages <- \(figure) paste(which(panel$figure == figure), collapse = " and ")
legend <- page_legends("Supplementary_Figure_4",
  pages = length(panel$figure), values = list(
    pages = length(panel$figure), figure_1_pages = on_pages("Figure 1"),
    figure_2_pages = on_pages("Figure 2"), max_proteins = LE_MAX_PROTEINS, clip = LE_CLIP,
    per_group = max(table(fit$targets$group)), fibre_df = enr$fibre_df,
    figure_3_rows = nrow(confirmed_rows(contrast_rows(enr, sens)))
  )
)
# Each page's heatmaps keep their size from the top of the page.
save_figure(
  panel$plot, "Supplementary_Figure_4", 178, max(page_height(legend), panel$height_mm), legend
)
invisible(panels)
