# Figure 1, pathways shifted by PAS: panel A with its title and a one-line note under it for each
# side column, its legend (03_Figures/figure_legends.txt). Then Supplementary Figures 1 and 2, and
# Supplementary Table 1 with their panels' tables, every protein in the three comparison contrasts
# and every contrast fgsea behind them.
source(here::here("00_Setup", "Shared_functions", "figures.R"))
source(here::here("00_Setup", "Shared_functions", "tables.R"))

panels <- run_panels("Figure_1")
fit <- readRDS(output_path("02_Statistics", "01_Fit", "fit.rds"))
enr <- readRDS(output_path("02_Statistics", "03_Enrichment", "enrichment.rds"))
notes <- c(FIBRE_NOTE, paste(
  "FDR B/C: the larger of the set's fgsea FDRs under models B and C (Supplementary Figure 2);",
  "area and ring as in the grid."
))
figure <- panels$A_pathways$plot +
  figure_annotation(
    "Pathways shifted by PAS",
    sprintf(
      paste(
        "fgsea, up to 6 sets per contrast, one per leading-edge group; ring: FDR ≤ %s;",
        "box: contrast that chose the row; bars: distinct sets"
      ),
      ALPHA
    ),
    notes
  )
save_figure(figure, "Figure_1", height_mm = panels$A_pathways$height_mm + notes_mm(notes))
figure_legend("Figure_1", values = list(
  alpha = ALPHA, mice = nrow(fit$targets), fibre_df = enr$fibre_df
))
write_figure_table(c(list(Figure_1 = panels), run_supplements("Figure_1")),
  full = list(
    protein_contrasts = filter(fit$protein_contrasts, contrast %in% COMPARISON_CONTRASTS),
    contrast_fgsea = enr$results
  ),
  holds = c(
    protein_contrasts = paste(
      "Every protein in the three comparison contrasts, full proteome and MitoCarta (01_Fit)."
    ),
    contrast_fgsea = paste(
      "Every fgsea set in every contrast, full proteome and MitoCarta (03_Enrichment)."
    )
  )
)
