# Supplementary Figure 4: the proteins behind every Figure 1 and Figure 2 row, one leading-edge
# heatmap slice per row at the contrast or trait that chose it, at most SETS_PER_PAGE slices to an
# A4 page, a figure's rows never sharing a page. plot is a list of pages; figure names the figure
# each page shows; leading_edges holds every leading-edge protein of every row, for Figure_3.R.
source(here::here("00_Setup", "Shared_functions", "helpers.R"))

inputs <- c(
  enrichment = output_path("02_Statistics", "03_Enrichment", "enrichment.rds"),
  sensitivity = output_path("02_Statistics", "05_Sensitivity", "sensitivity.rds"),
  fit = output_path("02_Statistics", "01_Fit", "fit.rds"),
  composition = output_path("02_Statistics", "02_Composition", "composition.rds"),
  proteins = output_path("01_Processing", "02_Quantification", "proteins.rds")
)
enr <- readRDS(inputs[["enrichment"]])
SETS_PER_PAGE <- 12
WIDTH_MM <- A4_MM[["width"]] - 2 * PAGE_MARGIN_MM

figure_1 <- contrast_rows(enr, readRDS(inputs[["sensitivity"]]))
figure_2 <- trait_rows(enr, 2, skip = figure_1$term)
data <- heatmap_data(
  readRDS(inputs[["fit"]]), readRDS(inputs[["composition"]])$pellet,
  readRDS(inputs[["proteins"]])$proteins$other$n.observations, enr$protein_fibre_r
)
# The left strip: Figure 1's block, or for Figure 2 the sex that chose the row.
sets <- list(
  `Figure 1` = figure_1,
  `Figure 2` = mutate(figure_2, block = names(SEX_NAMES)[match(sex, SEX_NAMES)])
)
pages <- sets |>
  map(\(s) {
    n_pages <- ceiling(nrow(s) / SETS_PER_PAGE)
    split(s, ceiling(seq_len(nrow(s)) * n_pages / nrow(s)))
  }) |>
  list_flatten()

list(
  plot = unname(map(pages, \(s) {
    leading_edge_panel(s, data, WIDTH_MM, row_mm = 1.9, column_mm = 4.6)$plot
  })),
  figure = str_remove(names(pages), "_\\d+$"),
  data = imap(sets, \(s, figure) {
    leading_edge_proteins(s, data$stats) |>
      left_join(select(s, term, block), by = "term") |>
      transmute(figure,
        block = as.character(block), set = term, key, universe, feature, gene, effect, fibre_r
      )
  }) |>
    list_rbind(),
  leading_edges = imap(sets, \(s, figure) {
    leading_edge_proteins(s, data$stats, n = Inf) |>
      transmute(figure, set = term, key, universe, feature, gene, effect, fibre_r)
  }) |>
    list_rbind()
)
