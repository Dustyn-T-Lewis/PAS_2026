# Supplementary Figure 5, supporting Figure 1: the leading-edge proteins of every Figure 1 row,
# panels A and B, mouse by mouse, one A4 page per share of rows, the legend on the first page and
# each later page marked as continued (03_Figures/supplementary_legends.txt). Figure_1.R runs
# this script and puts its proteins in Supplementary Table 1.
source(here::here("00_Setup", "Shared_functions", "figures.R"))

panels <- run_panels("Supplementary_Figure_5")
panel <- panels$A_leading_edge
enr <- readRDS(output_path("02_Statistics", "03_Enrichment", "enrichment.rds"))
fit <- readRDS(output_path("02_Statistics", "01_Fit", "fit.rds"))
on_pages <- \(figure) paste(range(which(panel$figure == figure)), collapse = " to ")
legend <- page_legends("Supplementary_Figure_5",
  pages = length(panel$figure), values = list(
    pages = length(panel$figure), panel_a_pages = on_pages("Figure 1A"),
    panel_b_pages = on_pages("Figure 1B"), clip = LE_CLIP,
    per_group = max(table(fit$targets$group)), fibre_df = enr$fibre_df
  )
)
# Each page's heatmaps keep their size from the top of the page.
save_figure(
  panel$plot, "Supplementary_Figure_5", 178, max(page_height(legend), panel$height_mm), legend
)
invisible(panels)
