# Figure 2, the proteins behind the pathway calls at the group level: one row per Figure 1A
# pathway that holds at the mouse level, one box per leading-edge protein, split by sex; its
# legend (03_Figures/figure_legends.txt). Then Supplementary Figure 4, the same proteins mouse by
# mouse for every Figure 1 row, and Supplementary Table 2: every leading-edge protein of every
# Figure 1 row, panels A and B, flagged where Figure 2 or Supplementary Figure 4 draws it.
source(here::here("00_Setup", "Shared_functions", "figures.R"))
source(here::here("00_Setup", "Shared_functions", "tables.R"))

panels <- run_panels("Figure_2")
panel <- panels$A_pathway_proteins
fit <- readRDS(output_path("02_Statistics", "01_Fit", "fit.rds"))
save_figure(panel$plot, "Figure_2", panel$width_mm, panel$height_mm)
figure_legend("Figure_2", values = list(
  rows = panel$rows, alpha = ALPHA, fdr_loose = FDR_LOOSE, max_proteins = LE_MAX_PROTEINS,
  clip = LE_CLIP
))

supplements <- run_supplements("Figure_2")
supp <- supplements$Supplementary_Figure_4$A_leading_edge
leading_edges <- supp$leading_edges
flag <- \(drawn) {
  paste(leading_edges$figure, leading_edges$set, leading_edges$feature) %in%
    paste(drawn$figure, drawn$term, drawn$feature)
}
write_figure_table(list(Figure_2 = panels),
  full = list(leading_edges = mutate(leading_edges,
    in_figure_2 = flag(panel$drawn), in_supp_4 = flag(supp$drawn)
  )),
  holds = c(leading_edges = paste(
    "Every leading-edge protein of every Figure 1 row (panels A and B), at the contrast or trait",
    "that chose the row (effect: log2 FC or slope there), with its fibre r, and whether Figure 2",
    "or Supplementary Figure 4 draws it."
  ))
)
