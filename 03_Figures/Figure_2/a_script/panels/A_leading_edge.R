# Figure 2: the proteins behind the Figure 1 panel A rows confirmed at the mouse level (singscore
# p <= 0.05 at the contrast that chose the row), one leading-edge heatmap slice per row at that
# contrast, in two columns of slices. Figure_2.R flags the proteins drawn in Supplementary Table 2,
# so the panel writes no sheet of its own.
source(here::here("00_Setup", "Shared_functions", "figures.R"))

inputs <- c(
  enrichment = output_path("02_Statistics", "03_Enrichment", "enrichment.rds"),
  sensitivity = output_path("02_Statistics", "05_Sensitivity", "sensitivity.rds"),
  fit = output_path("02_Statistics", "01_Fit", "fit.rds"),
  composition = output_path("02_Statistics", "02_Composition", "composition.rds"),
  proteins = output_path("01_Processing", "02_Quantification", "proteins.rds")
)
enr <- readRDS(inputs[["enrichment"]])
sets <- confirmed_rows(contrast_rows(enr, readRDS(inputs[["sensitivity"]])))
data <- heatmap_data(
  readRDS(inputs[["fit"]]), readRDS(inputs[["composition"]])$pellet,
  readRDS(inputs[["proteins"]])$proteins$other$n.observations, enr$protein_fibre_r
)
WIDTH_MM <- 200
panel <- leading_edge_panel(sets, data, WIDTH_MM,
  title = "Proteins Behind the Main Pathway Calls",
  subtitle = sprintf(
    "Figure 1A rows at mouse-level p ≤ %s; up to %d proteins each; cells: log2 vs own-sex VEH",
    ALPHA, LE_MAX_PROTEINS
  ),
  columns = 2, row_mm = 1.9
)

list(
  plot = panel$plot,
  rows = nrow(sets),
  drawn = transmute(leading_edge_proteins(sets, data$stats), figure = "Figure 1A", term, feature),
  width_mm = WIDTH_MM,
  height_mm = panel$height_mm
)
