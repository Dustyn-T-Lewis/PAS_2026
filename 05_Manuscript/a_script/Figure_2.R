# Figure 2, pathways that track the phenotypes: the 04_Figures/Figure_2 panel with its title, a
# one-line note under it for each side column (the full caption is in 05_Manuscript/README.md),
# and its workbook.
source(here::here("00_Setup", "Shared_functions", "helpers.R"))

panels <- run_panels("Figure_2", "a_trait_pathways")
notes <- c(FIBRE_NOTE, "FDR B/C: empty, as models B and C were not fitted for trait associations.")
figure <- panels$a_trait_pathways$plot +
  figure_annotation(
    "Pathways that track the phenotypes",
    sprintf(
      paste(
        "fgsea on trait association within sex, ≤ 2 sets per sex per trait, none from Figure 1;",
        "ring: FDR ≤ %s; box: choosing trait; shade: its sex"
      ),
      ALPHA
    ),
    notes
  )
save_figure(figure, "Figure_2",
  height_mm = panels$a_trait_pathways$height_mm + notes_mm(notes)
)
write_figure_workbook(panels, "Figure_2")
