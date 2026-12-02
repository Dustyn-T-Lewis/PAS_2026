# Figure 3, the proteins behind the main pathway calls: panel A with its title and a one-line note
# under it (the full caption is in 03_Figures/README.md). Then Supplementary Figure 4, and
# Supplementary Table 3 with both figures' panel tables and every leading-edge protein of every
# Figure 1 and Figure 2 row, with its fibre r.
source(here::here("00_Setup", "Shared_functions", "helpers.R"))

panels <- run_panels("Figure_3")
notes <- sprintf(
  paste(
    "Figure 1 rows with |fibre r| < %s and FDR ≤ %s under models B and C. Cells: log2 abundance",
    "minus the protein's mean in its own sex's VEH mice; left strip: the protein's |fibre r|."
  ),
  FIBRE_R, ALPHA
)
figure <- panels$A_leading_edge$plot +
  figure_annotation("Proteins behind the main pathway calls", notes = notes)
save_figure(figure, "Figure_3", height_mm = panels$A_leading_edge$height_mm + 6 + notes_mm(notes))
supplements <- run_supplements("Figure_3")
write_figure_table(c(list(Figure_3 = panels), supplements),
  full = list(leading_edges = supplements$Supplementary_Figure_4$A_leading_edge$leading_edges),
  holds = c(leading_edges = paste(
    "Every leading-edge protein of every Figure 1 and Figure 2 row, at the contrast or trait that",
    "chose the row, with its fibre r."
  ))
)
