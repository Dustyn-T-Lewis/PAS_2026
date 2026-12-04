# Figure 2: the pathway sets that follow each phenotype within each sex (fgsea on the association t,
# FDR <= 0.05, one set per group sharing a leading edge), up to two per sex per trait, sets Figure 1
# lists passed over. Each row is drawn in the three contrasts and at every trait in both sexes,
# shaded for the sex that chose it and ringed at FDR <= 0.05, each row boxed in the trait column
# that chose it, with its fibre r beside it. Every row is also in Supplementary Figure 3, whose
# sheets flag it, so this panel writes no sheet of its own.
source(here::here("00_Setup", "Shared_functions", "figures.R"))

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
  inner_join(select(rows, term, block), by = "term") |>
  arrange(block, match(term, rows$term))
grid <- pathway_grid(
  transmute(drawn, term, column, value = NES, p = fdr, sig = fdr <= ALPHA), rows,
  distinct(drawn, column, column_block, label),
  tones = SEX_TRAIT_TONES, chosen = distinct(rows, block, column = key, term),
  column_mm = COLUMN_MM, row_mm = ROW_MM, side_columns = TRUE
)

list(
  plot = grid,
  rows = rows,
  rows_per_sex = ROWS_PER_SEX,
  height_mm = grid_body_mm(rows, row_mm = ROW_MM) + 40
)
