# Figure 2, pathways that track the phenotypes: panel A with its title and a one-line note under it
# for each side column (the full caption is in 03_Figures/README.md). Then Supplementary Figure 3,
# and Supplementary Table 2 with both figures' panel tables and every association fgsea.
source(here::here("00_Setup", "Shared_functions", "helpers.R"))

panels <- run_panels("Figure_2")
notes <- c(FIBRE_NOTE, "FDR B/C: empty, as models B and C were not fitted for trait associations.")
figure <- panels$A_trait_pathways$plot +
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
  height_mm = panels$A_trait_pathways$height_mm + notes_mm(notes)
)
enr <- readRDS(output_path("02_Statistics", "03_Enrichment", "enrichment.rds"))
write_figure_table(c(list(Figure_2 = panels), run_supplements("Figure_2")),
  full = list(association_fgsea = enr$association_fgsea),
  holds = c(association_fgsea = paste(
    "Every fgsea set at every trait within each sex, full proteome and MitoCarta (03_Enrichment)."
  ))
)
