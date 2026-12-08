# Supplementary Figure 4, supporting Figure 2: the leading-edge proteins of the Figure 1 panel A
# rows that Figure 2 does not draw and of every panel B row, one A4 page per panel's share of
# rows, the legend on the first page and each later page marked as continued
# (03_Figures/supplementary_legends.txt). Figure_2.R runs this script and puts its proteins in
# Supplementary Table 2.
source(here::here("00_Setup", "Shared_functions", "figures.R"))

panels <- run_panels("Supplementary_Figure_4")
panel <- panels$A_leading_edge
enr <- readRDS(output_path("02_Statistics", "03_Enrichment", "enrichment.rds"))
sens <- readRDS(output_path("02_Statistics", "05_Sensitivity", "sensitivity.rds"))
fit <- readRDS(output_path("02_Statistics", "01_Fit", "fit.rds"))
on_pages <- \(figure) paste(which(panel$figure == figure), collapse = " and ")
legend <- page_legends("Supplementary_Figure_4",
  pages = length(panel$figure), values = list(
    pages = length(panel$figure), panel_a_pages = on_pages("Figure 1A"),
    panel_b_pages = on_pages("Figure 1B"), max_proteins = LE_MAX_PROTEINS, clip = LE_CLIP,
    per_group = max(table(fit$targets$group)), fibre_df = enr$fibre_df,
    figure_2_rows = nrow(confirmed_rows(contrast_rows(enr, sens)))
  )
)
# Each page's heatmaps keep their size from the top of the page.
save_figure(
  panel$plot, "Supplementary_Figure_4", 178, max(page_height(legend), panel$height_mm), legend
)
invisible(panels)
