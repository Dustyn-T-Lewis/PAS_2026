# Figure 1, pathways shifted by PAS: the 04_Figures/Figure_1 panel with its title, a one-line note
# under it for each side column (the full caption is in 05_Manuscript/README.md), and its workbook.
source(here::here("00_Setup", "Shared_functions", "helpers.R"))

panels <- run_panels("Figure_1", "a_pathways")
notes <- c(FIBRE_NOTE, MODEL_NOTE)
figure <- panels$a_pathways$plot +
  figure_annotation(
    "Pathways shifted by PAS",
    sprintf(
      paste(
        "fgsea, up to 6 sets per contrast, one per leading-edge group; ring: FDR ≤ %s;",
        "box: contrast that chose the rows; bars: distinct sets"
      ),
      ALPHA
    ),
    notes
  )
save_figure(figure, "Figure_1", height_mm = panels$a_pathways$height_mm + notes_mm(notes))
write_figure_workbook(panels, "Figure_1")
