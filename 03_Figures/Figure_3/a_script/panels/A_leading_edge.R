# Figure 3: the proteins behind the Figure 1 rows whose leading edge does not follow the fibre score
# (absolute fibre r below 0.5) and that hold at FDR <= 0.05 under models B and C, one leading-edge
# heatmap slice per row at the contrast that chose it, in two columns of slices. Figure_3.R flags
# the proteins drawn in Supplementary Table 3, so the panel writes no sheet of its own.
source(here::here("00_Setup", "Shared_functions", "figures.R"))

inputs <- c(
  enrichment = output_path("02_Statistics", "03_Enrichment", "enrichment.rds"),
  sensitivity = output_path("02_Statistics", "05_Sensitivity", "sensitivity.rds"),
  fit = output_path("02_Statistics", "01_Fit", "fit.rds"),
  composition = output_path("02_Statistics", "02_Composition", "composition.rds"),
  proteins = output_path("01_Processing", "02_Quantification", "proteins.rds")
)
enr <- readRDS(inputs[["enrichment"]])
sets <- figure_3_rows(contrast_rows(enr, readRDS(inputs[["sensitivity"]])))
data <- heatmap_data(
  readRDS(inputs[["fit"]]), readRDS(inputs[["composition"]])$pellet,
  readRDS(inputs[["proteins"]])$proteins$other$n.observations, enr$protein_fibre_r
)
WIDTH_MM <- 200
panel <- leading_edge_panel(sets, data, WIDTH_MM,
  title = "Proteins Behind the Main Pathway Calls",
  subtitle = sprintf(
    paste(
      "Figure 1 rows with absolute fibre r < %s that hold at FDR ≤ %s under models B and C;",
      "up to %d proteins each; cells: log2 vs own-sex VEH"
    ),
    FIBRE_R, ALPHA, LE_MAX_PROTEINS
  ),
  columns = 2, row_mm = 1.9
)

list(
  plot = panel$plot,
  rows = nrow(sets),
  drawn = transmute(leading_edge_proteins(sets, data$stats), figure = "Figure 1", term, feature),
  width_mm = WIDTH_MM,
  height_mm = panel$height_mm
)
