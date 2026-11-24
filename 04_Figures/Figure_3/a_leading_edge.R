# Figure 3: the proteins behind the Figure 1 rows whose leading edge does not follow the fibre score
# and that hold under models B and C (figure_3_rows()), one leading-edge heatmap slice per row at
# the contrast that chose it, in two columns of slices. Supplementary Figure 4 draws every row.
source(here::here("00_Setup", "Shared_functions", "helpers.R"))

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
panel <- leading_edge_panel(sets, data, FIGURE_WIDTH_MM, columns = 2, row_mm = 1.9)

list(
  plot = panel$plot,
  data = leading_edge_proteins(sets, data$stats) |>
    left_join(select(sets, term, block, contrast), by = "term") |>
    transmute(
      block = as.character(block), set = term, contrast, universe, feature, gene,
      logFC = effect, fibre_r
    ),
  height_mm = panel$height_mm
)
