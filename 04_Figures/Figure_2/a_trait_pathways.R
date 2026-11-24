# Figure 2: the pathway sets that follow each phenotype within each sex (trait_rows(): fgsea on the
# association t, FDR <= 0.05, one set per group sharing a leading edge), up to two per sex per
# trait, sets Figure 1 lists passed over. Each row is drawn in the three contrasts and at every
# trait in both sexes, shaded for the sex that chose it and ringed at FDR <= 0.05, each block boxed
# in the trait column of each sex that chose its rows, with each row's fibre r beside it (the
# model B/C column stays empty: those models were not fitted for traits). Bars under the grid
# count each column's distinct significant sets by direction and database.
source(here::here("00_Setup", "Shared_functions", "helpers.R"))

inputs <- c(
  enrichment = output_path("02_Statistics", "03_Enrichment", "enrichment.rds"),
  sensitivity = output_path("02_Statistics", "05_Sensitivity", "sensitivity.rds")
)
enr <- readRDS(inputs[["enrichment"]])
# As Figure 1, so the two figures read on one scale.
COLUMN_MM <- 6.2
# Rows tall enough for a set name wrapped onto two lines.
ROW_MM <- 4.8
ROWS_PER_SEX <- 2

figure_1 <- contrast_rows(enr, readRDS(inputs[["sensitivity"]]))
rows <- trait_rows(enr, ROWS_PER_SEX, skip = figure_1$term)
drawn <- contrast_trait_cells(enr, rows$term) |>
  inner_join(select(rows, term, block, chosen_sex = sex), by = "term") |>
  arrange(block, match(term, rows$term)) |>
  mutate(selected = shown & !is.na(phenotype) & block == TRAIT_SHORT[phenotype])
columns <- distinct(drawn, column, column_block, label)
grid <- pathway_grid(
  transmute(drawn, term, column, value = NES, p = fdr, sig = fdr <= ALPHA), rows, columns,
  tones = SEX_TRAIT_TONES,
  chosen = distinct(rows, block, column = key),
  column_labels = FALSE, column_mm = COLUMN_MM, row_mm = ROW_MM, side_columns = TRUE
)

# Significant sets per column, direction and database: all of them, and the distinct ones the bars
# draw.
counts <- column_counts(enr)
bars <- count_bars(
  transmute(counts, column, direction, collection, n = distinct_fdr_le_0.05), columns,
  column_mm = COLUMN_MM
)

list(
  plot = grid_with_bars(grid, bars),
  data = list(
    rows = transmute(rows,
      block = as.character(block), set = term, collection, label, chosen_in = code, universe,
      NES, fdr = padj, fibre_r, fibre_p = p_fibre
    ),
    cells = transmute(drawn,
      block = as.character(block), set = term, collection, universe, contrast, sex, phenotype,
      NES, fdr, shown, selected, chosen_sex
    ),
    counts = semi_join(counts, columns, by = "column")
  ),
  height_mm = grid_body_mm(rows, row_mm = ROW_MM) + BAR_MM + 34
)
