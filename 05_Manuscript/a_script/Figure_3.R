# Figure 3, the proteins behind the main pathway calls: the 04_Figures/Figure_3 panel with its
# title, a one-line note under it (the full caption is in 05_Manuscript/README.md), and its
# workbook.
source(here::here("00_Setup", "Shared_functions", "helpers.R"))

panels <- run_panels("Figure_3", "a_leading_edge")
notes <- sprintf(
  paste(
    "Figure 1 rows with |fibre r| < %s and FDR ≤ %s under models B and C. Cells: log2 abundance",
    "minus the protein's mean in its own sex's VEH mice; left strip: the protein's |fibre r|."
  ),
  FIBRE_R, ALPHA
)
figure <- panels$a_leading_edge$plot +
  figure_annotation("Proteins behind the main pathway calls", notes = notes)
save_figure(figure, "Figure_3", height_mm = panels$a_leading_edge$height_mm + 6 + notes_mm(notes))
write_figure_workbook(panels, "Figure_3")
