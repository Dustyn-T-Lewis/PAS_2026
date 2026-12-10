# Supplementary Figure 4, supporting Figure 1 panel A: every leading-edge protein of every panel
# A row at the group level, one A4 page per block, the legend on the first page
# (03_Figures/supplementary_legends.txt). Figure_1.R runs this script.
source(here::here("00_Setup", "Shared_functions", "figures.R"))

panels <- run_panels("Supplementary_Figure_4")
panel <- panels$A_pathway_proteins
legend <- page_legends("Supplementary_Figure_4",
  pages = length(panel$plot), values = list(
    pages = length(panel$plot), rows = panel$rows, proteins = panel$proteins, alpha = ALPHA,
    fdr_loose = FDR_LOOSE, clip = panel$clip
  )
)
save_figure(
  panel$plot, "Supplementary_Figure_4", 178, max(page_height(legend), panel$height_mm), legend
)
invisible(panels)
