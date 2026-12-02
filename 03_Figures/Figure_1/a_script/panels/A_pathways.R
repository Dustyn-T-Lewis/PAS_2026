# Figure 1: the pathway sets each comparison contrast shows (contrast_rows(): fgsea FDR <= 0.05,
# one set per group sharing a leading edge, up to six a block), each drawn in all three contrasts
# and at every trait in both sexes, ringed at FDR <= 0.05, each block boxed in the contrast or
# contrasts that chose its rows, with each row's fibre r and its FDR under models B and C beside
# it. Bars under the grid count each column's distinct significant sets by direction and database.
source(here::here("00_Setup", "Shared_functions", "helpers.R"))

inputs <- c(
  enrichment = output_path("02_Statistics", "03_Enrichment", "enrichment.rds"),
  sensitivity = output_path("02_Statistics", "05_Sensitivity", "sensitivity.rds")
)
enr <- readRDS(inputs[["enrichment"]])
# Narrow enough that the side columns fit the 180 mm width.
COLUMN_MM <- 6.2
# Rows tall enough for a set name wrapped onto two lines.
ROW_MM <- 4.8

rows <- contrast_rows(enr, readRDS(inputs[["sensitivity"]]))
drawn <- contrast_trait_cells(enr, rows$term) |>
  inner_join(select(rows, term, block), by = "term") |>
  arrange(block, match(term, rows$term)) |>
  mutate(
    selected = shown & !is.na(contrast) &
      (block == CONTRAST_SHORT[contrast] | block == "MitoCarta")
  )
columns <- distinct(drawn, column, column_block, label)
# Significant sets per column, direction and database: all of them, and the distinct ones the bars
# draw. MitoCarta sets count in their contrast's or trait's column.
counts <- column_counts(enr)
grid <- pathway_grid(
  transmute(drawn, term, column, value = NES, p = fdr, sig = fdr <= ALPHA), rows, columns,
  tones = BLOCK_KEYS, chosen = distinct(filter(drawn, selected), block, column),
  column_labels = FALSE, column_mm = COLUMN_MM, row_mm = ROW_MM, side_columns = TRUE
)

bars <- count_bars(
  transmute(counts, column, direction, collection, n = distinct_fdr_le_0.05), columns,
  column_mm = COLUMN_MM
)

list(
  plot = grid_with_bars(grid, bars),
  data = list(
    rows = transmute(rows,
      block = as.character(block), set = term, collection, label, chosen_in = contrast,
      universe, NES, fdr = padj, fibre_r, fibre_p = p_fibre, fdr_B, fdr_C, fdr_bc,
      in_figure_3 = term %in% figure_3_rows(rows)$term
    ),
    cells = transmute(drawn,
      block = as.character(block), set = term, collection, universe, contrast, sex, phenotype,
      NES, fdr, shown, selected
    ),
    counts = semi_join(counts, columns, by = "column")
  ),
  height_mm = grid_body_mm(rows, row_mm = ROW_MM) + BAR_MM + 34
)
