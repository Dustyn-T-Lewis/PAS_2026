# Figure 2: the pathway sets that follow each phenotype within each sex (fgsea on the association t,
# FDR <= 0.05, one set per group sharing a leading edge), up to two per sex per trait, sets Figure 1
# lists passed over. Each row is drawn in the three contrasts and at every trait in both sexes,
# shaded in its trait's colour and ringed at FDR <= 0.05, each row boxed in the trait column that
# chose it, with its fibre r on the left and the leading edge of the choosing trait on the right.
# Every row is also in Supplementary Figure 3, whose sheets flag it, so this panel writes no sheet
# of its own.
source(here::here("00_Setup", "Shared_functions", "figures.R"))

inputs <- c(
  enrichment = output_path("02_Statistics", "03_Enrichment", "enrichment.rds"),
  sensitivity = output_path("02_Statistics", "05_Sensitivity", "sensitivity.rds")
)
enr <- readRDS(inputs[["enrichment"]])
ROWS_PER_SEX <- 2

figure_1 <- contrast_rows(enr, readRDS(inputs[["sensitivity"]]))
rows <- trait_rows(enr, ROWS_PER_SEX, skip = figure_1$term)
drawn <- contrast_trait_grid(
  enr, rows, "Pathways That Track the Phenotypes",
  sprintf(
    paste(
      "fgsea on trait association within sex, ≤ %d sets per sex per trait, none from Figure 1;",
      "ring: FDR ≤ %s; box: chosen in<br>%s"
    ),
    ROWS_PER_SEX, ALPHA, database_key(intersect(names(DATABASE_COLOURS), rows$collection))
  ),
  row_labels = FALSE
)

list(
  plot = list(
    side = side_grid(rows),
    grid = drawn$grid + theme_key() + theme(plot.margin = margin(1.5, 0, 0, 1.5)),
    edges = edge_bars(rows)
  ),
  rows = rows,
  rows_per_sex = ROWS_PER_SEX
)
