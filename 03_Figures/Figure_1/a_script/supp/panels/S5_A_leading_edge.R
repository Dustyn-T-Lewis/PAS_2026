# Supplementary Figure 5: every leading-edge protein of every Figure 1 row, panels A and B, mouse
# by mouse: one heatmap slice per row at the contrast or trait that chose it, as many slices to
# an A4 page as ROWS_PER_PAGE proteins allow, a panel's rows never sharing a page. Pages of panel
# B rows carry a top bar for each trait on the page. The composite reads which panel each page
# shows; Figure_1.R puts every protein drawn in Supplementary Table 1's leading_edges sheet, so
# the panel writes no sheet of its own.
source(here::here("00_Setup", "Shared_functions", "figures.R"))

inputs <- c(
  enrichment = output_path("02_Statistics", "03_Enrichment", "enrichment.rds"),
  fit = output_path("02_Statistics", "01_Fit", "fit.rds"),
  composition = output_path("02_Statistics", "02_Composition", "composition.rds"),
  proteins = output_path("01_Processing", "02_Quantification", "proteins.rds")
)
enr <- readRDS(inputs[["enrichment"]])
ROWS_PER_PAGE <- 95
# The supplementary page column.
WIDTH_MM <- 178
COLUMN_MM <- 5.6
ROW_MM <- 2.1

panel_a <- contrast_rows(enr)
panel_b <- trait_rows(enr, skip = panel_a$term)
data <- heatmap_data(
  readRDS(inputs[["fit"]]), readRDS(inputs[["composition"]])$pellet,
  readRDS(inputs[["proteins"]])$proteins$other$n.observations, enr$protein_fibre_r
)
# The left strip: panel A's block, or for panel B the sex that chose the row.
sets <- list(
  `Figure 1A` = panel_a,
  `Figure 1B` = mutate(panel_b,
    block = str_to_title(sex), tone = strong(block)
  )
)
# A new page starts when the next slice would pass ROWS_PER_PAGE proteins.
pages <- sets |>
  map(\(s) {
    proteins <- count(leading_edge_proteins(s, data$stats), term)
    proteins <- proteins$n[match(s$term, proteins$term)]
    page <- accumulate(proteins, .init = c(page = 1, rows = 0), \(at, n) {
      if (at[["rows"]] + n > ROWS_PER_PAGE && at[["rows"]] > 0) {
        c(page = at[["page"]] + 1, rows = n)
      } else {
        c(page = at[["page"]], rows = at[["rows"]] + n)
      }
    })
    split(s, map_dbl(page[-1], "page"))
  }) |>
  list_flatten()
figure <- str_remove(names(pages), "_\\d+$")
titles <- c(
  `Figure 1A` = "Leading-Edge Proteins per Mouse, Figure 1A Rows",
  `Figure 1B` = "Leading-Edge Proteins per Mouse, Figure 1B Rows"
)
drawn <- map2(pages, figure, \(s, f) {
  leading_edge_panel(s, data, WIDTH_MM,
    row_mm = ROW_MM, column_mm = COLUMN_MM,
    traits = if (f == "Figure 1B") intersect(names(TRAIT_SHORT), s$phenotype) else character(),
    title = titles[[f]],
    subtitle = sprintf(
      "Every leading-edge protein of each row, at the %s that chose it",
      if (f == "Figure 1A") "contrast" else "trait"
    )
  )
})

list(
  plot = unname(map(drawn, "plot")),
  height_mm = unname(map_dbl(drawn, "height_mm")),
  figure = figure,
  leading_edges = imap(sets, \(s, f) {
    leading_edge_proteins(s, data$stats) |>
      left_join(select(s, term, block), by = "term") |>
      transmute(
        figure = f, block = as.character(block), set = term, key, universe, feature, gene,
        effect, fibre_r
      )
  }) |>
    list_rbind()
)
