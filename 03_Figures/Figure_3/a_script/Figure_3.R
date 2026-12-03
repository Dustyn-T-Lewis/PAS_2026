# Figure 3, the proteins behind the main pathway calls: panel A with its title and a one-line note
# under it, its legend (03_Figures/figure_legends.txt). Then Supplementary Figure 4, and
# Supplementary Table 3: every leading-edge protein of every Figure 1 and Figure 2 row with its
# fibre r, flagged where Figure 3 or Supplementary Figure 4 draws it.
source(here::here("00_Setup", "Shared_functions", "figures.R"))
source(here::here("00_Setup", "Shared_functions", "tables.R"))

panels <- run_panels("Figure_3")
panel <- panels$A_leading_edge
enr <- readRDS(output_path("02_Statistics", "03_Enrichment", "enrichment.rds"))
fit <- readRDS(output_path("02_Statistics", "01_Fit", "fit.rds"))
notes <- paste(
  "Cells: log2 abundance minus the protein's mean in its own sex's VEH mice; left strip: the",
  "protein's absolute fibre r."
)
figure <- panel$plot +
  figure_annotation(
    "Proteins behind the main pathway calls",
    sprintf(
      paste(
        "Figure 1 rows with absolute fibre r < %s that hold at FDR ≤ %s under models B and C;",
        "up to %d proteins each"
      ),
      FIBRE_R, ALPHA, LE_MAX_PROTEINS
    ),
    notes
  )
save_figure(figure, "Figure_3", height_mm = panel$height_mm + 10 + notes_mm(notes))
figure_legend("Figure_3", values = list(
  rows = panel$rows, fibre_r = FIBRE_R, alpha = ALPHA, max_proteins = LE_MAX_PROTEINS,
  clip = LE_CLIP, per_group = max(table(fit$targets$group))
))

supplements <- run_supplements("Figure_3")
supp <- supplements$Supplementary_Figure_4$A_leading_edge
leading_edges <- supp$leading_edges
flag <- \(drawn) {
  paste(leading_edges$figure, leading_edges$set, leading_edges$feature) %in%
    paste(drawn$figure, drawn$term, drawn$feature)
}
write_figure_table(list(Figure_3 = panels),
  full = list(leading_edges = mutate(leading_edges,
    in_figure_3 = flag(panel$drawn), in_supp_4 = flag(supp$drawn)
  )),
  holds = c(leading_edges = paste(
    "Every leading-edge protein of every Figure 1 and Figure 2 row, at the contrast or trait that",
    "chose the row (effect: log2 FC or slope there), with its fibre r, and whether Figure 3 or",
    "Supplementary Figure 4 draws it."
  ))
)
