# Figure 1 A: the pathway sets PAS shifts. Each comparison contrast (female, male, treatment ×
# sex) lists the five sets with the smallest fgsea FDR in each direction (FDR <= 0.05 and kept by
# fgsea::collapsePathways), sorted by NES; the last block lists six MitoCarta sets, grouped by the
# contrast that chose them. Every row is drawn in all three contrasts: fill NES, area FDR, ringed
# at FDR <= 0.05 and boxed in the contrast that chose it. Bars under the grid count each
# contrast's distinct significant sets by direction and database. The sheet also carries each
# row's mouse-level singscore p and its fibre r, which S1 Figure O draws.
source(here::here("03_Figures", "Figure_1", "a_script", "pathway_rows.R"))

enrichment <- readRDS(output_path("02_Statistics", "03_Enrichment", "enrichment.rds"))

pathway_panel(
  enrichment, contrast_rows(enrichment), "Pathways Shifted by PAS",
  "5 up, 5 down per contrast<br>box: the contrast that chose the row",
  blocks = "Contrast", chosen = c(chosen_in = "contrast")
)
