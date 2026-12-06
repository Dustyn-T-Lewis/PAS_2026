# Figure 1: the pathway sets each comparison contrast shows (fgsea FDR <= 0.05, one set per group
# sharing a leading edge, up to six a block), each drawn in all three contrasts and at every trait
# in both sexes, ringed at FDR <= 0.05, each row boxed in the contrast that chose it, with its
# fibre r and its FDR under models B and C on the left and the leading edge of the choosing
# contrast on the right. Bars under the grid count each column's distinct significant sets by
# direction and database, on one scale.
source(here::here("00_Setup", "Shared_functions", "figures.R"))

inputs <- c(
  enrichment = output_path("02_Statistics", "03_Enrichment", "enrichment.rds"),
  sensitivity = output_path("02_Statistics", "05_Sensitivity", "sensitivity.rds")
)
enr <- readRDS(inputs[["enrichment"]])

rows <- contrast_rows(enr, readRDS(inputs[["sensitivity"]]))
drawn <- contrast_trait_grid(
  enr, rows, "Pathways Shifted by PAS",
  sprintf(
    "fgsea, ≤ 6 sets per contrast, one per leading-edge group; ring: FDR ≤ %s; box: chosen in",
    ALPHA
  ),
  row_labels = FALSE
)
# Significant sets per column, direction and database: all of them, and the distinct ones the bars
# draw. MitoCarta sets count in their contrast's or trait's column.
counts <- column_counts(enr)
bars <- counts |>
  semi_join(drawn$columns, by = c(column = "key")) |>
  filter(distinct_fdr_le_0.05 > 0) |>
  transmute(
    column = factor(column, drawn$columns$key),
    column_block = factor(column_block, COLUMN_BLOCKS), up = direction == "up",
    database = factor(collection, names(DATABASE_COLOURS)),
    value = if_else(up, 1L, -1L) * distinct_fdr_le_0.05
  )

list(
  plot = list(
    side = side_grid(rows),
    grid = drawn$grid + theme_key() + theme(
      axis.text.x = element_blank(), plot.margin = margin(1.5, 0, 0, 1.5)
    ),
    edges = edge_bars(rows),
    bars = set_count_bars(
      bars, drawn$columns, sprintf("Sets, FDR ≤ %s<br>down · up", ALPHA),
      nrow = 2, angled = TRUE
    ) +
      theme(plot.margin = margin(0, 1.5, 1.5, 1.5))
  ),
  data = list(
    rows = transmute(rows,
      block = as.character(block), set = term, collection, label, chosen_in = contrast,
      universe, NES, fdr = padj, fibre_r, fibre_p = p_fibre, fdr_B, fdr_C, fdr_bc,
      in_figure_3 = term %in% figure_3_rows(rows)$term
    ),
    cells = transmute(drawn$cells,
      block = as.character(block), set = term, collection, universe, contrast, sex, phenotype,
      NES, fdr, shown, selected = paste(term, column) %in% paste(rows$term, rows$key)
    ),
    counts = semi_join(counts, drawn$columns, by = c(column = "key"))
  ),
  rows = nrow(rows)
)
