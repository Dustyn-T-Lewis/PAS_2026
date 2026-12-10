# Supplementary Figure 4, supporting Figure 1 panel A: the leading-edge proteins of every panel A
# row in every mouse, on as many A4 pages as they need, the legend on the first page
# (03_Figures/supplementary_legends.txt). Figure_1.R runs this script and puts the proteins drawn
# in Supplementary Table 1.
source(here::here("00_Setup", "Shared_functions", "figures.R"))

panels <- run_panels("Supplementary_Figure_4")
panel <- panels$A_leading_edge
fit <- readRDS(output_path("02_Statistics", "01_Fit", "fit.rds"))
legend <- page_legends("Supplementary_Figure_4",
  pages = length(panel$plot), values = list(
    pages = length(panel$plot), pathways = panel$pathways, proteins = panel$proteins,
    clip = panel$clip, per_group = max(table(fit$targets$group))
  )
)
save_figure(
  panel$plot, "Supplementary_Figure_4", 178, max(page_height(legend), panel$height_mm), legend
)
invisible(panels)
