# Supplementary Figure 4: the proteins behind the Figure 1 rows that Figure 3 does not draw and
# behind every Figure 2 row, one leading-edge heatmap slice per row at the contrast or trait that
# chose it, at most twelve slices to an A4 page, a figure's rows never sharing a page. Pages of
# Figure 2 rows carry a top bar for each trait on the page. The composite reads which figure each
# page shows; Figure_3.R reads the proteins drawn and every leading-edge protein for Supplementary
# Table 3, so the panel writes no sheet of its own.
source(here::here("00_Setup", "Shared_functions", "figures.R"))

inputs <- c(
  enrichment = output_path("02_Statistics", "03_Enrichment", "enrichment.rds"),
  sensitivity = output_path("02_Statistics", "05_Sensitivity", "sensitivity.rds"),
  fit = output_path("02_Statistics", "01_Fit", "fit.rds"),
  composition = output_path("02_Statistics", "02_Composition", "composition.rds"),
  proteins = output_path("01_Processing", "02_Quantification", "proteins.rds")
)
enr <- readRDS(inputs[["enrichment"]])
SETS_PER_PAGE <- 12
# The supplementary page column.
WIDTH_MM <- 178
COLUMN_MM <- 5.6
ROW_MM <- 2.1

figure_1 <- contrast_rows(enr, readRDS(inputs[["sensitivity"]]))
in_figure_3 <- confirmed_rows(figure_1)$term
figure_2 <- trait_rows(enr, 2, skip = figure_1$term)
data <- heatmap_data(
  readRDS(inputs[["fit"]]), readRDS(inputs[["composition"]])$pellet,
  readRDS(inputs[["proteins"]])$proteins$other$n.observations, enr$protein_fibre_r
)
# The left strip: Figure 1's block, or for Figure 2 the sex that chose the row.
sets <- list(
  `Figure 1` = filter(figure_1, !term %in% in_figure_3),
  `Figure 2` = mutate(figure_2,
    block = names(SEX_NAMES)[match(sex, SEX_NAMES)], tone = strong(block)
  )
)
pages <- sets |>
  map(\(s) {
    n_pages <- ceiling(nrow(s) / SETS_PER_PAGE)
    split(s, ceiling(seq_len(nrow(s)) * n_pages / nrow(s)))
  }) |>
  list_flatten()
figure <- str_remove(names(pages), "_\\d+$")
titles <- c(
  `Figure 1` = "Leading-Edge Proteins, Figure 1 Rows Not in Figure 3",
  `Figure 2` = "Leading-Edge Proteins, Figure 2 Rows"
)
drawn <- map2(pages, figure, \(s, f) {
  leading_edge_panel(s, data, WIDTH_MM,
    row_mm = ROW_MM, column_mm = COLUMN_MM,
    traits = if (f == "Figure 2") intersect(names(TRAIT_SHORT), s$phenotype) else character(),
    title = titles[[f]],
    subtitle = sprintf(
      "Up to %d proteins per row, at the %s that chose it", LE_MAX_PROTEINS,
      if (f == "Figure 1") "contrast" else "trait"
    )
  )
})

list(
  plot = unname(map(drawn, "plot")),
  height_mm = unname(map_dbl(drawn, "height_mm")),
  figure = figure,
  drawn = imap(sets, \(s, f) {
    transmute(leading_edge_proteins(s, data$stats), figure = f, term, feature)
  }) |>
    list_rbind(),
  leading_edges = imap(c(list(`Figure 1` = figure_1), sets["Figure 2"]), \(s, f) {
    leading_edge_proteins(s, data$stats, n = Inf) |>
      left_join(select(s, term, block), by = "term") |>
      transmute(
        figure = f, block = as.character(block), set = term, key, universe, feature, gene,
        effect, fibre_r
      )
  }) |>
    list_rbind()
)
