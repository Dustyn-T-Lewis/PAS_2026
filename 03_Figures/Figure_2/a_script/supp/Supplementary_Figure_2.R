# Supplementary Figure 2, supporting Figure 2 panel A: every measured protein of every complex on
# one A4 page with its legend (03_Figures/supplementary_legends.txt). Figure_2.R runs this script
# and puts the panel's table in Supplementary Table 2.
source(here::here("00_Setup", "Shared_functions", "figures.R"))

panels <- run_panels("Supplementary_Figure_2")
legend <- legend_of("Supplementary_Figure_2", values = list(
  alpha = ALPHA, fdr_loose = FDR_LOOSE, complexes = panels$A_complex_proteins$complexes,
  min_pellets = MIN_PELLETS
))
save_figure(
  letter_titles(list(panels$A_complex_proteins$plot))[[1]], "Supplementary_Figure_2", 178,
  page_height(legend), legend
)
invisible(panels)
