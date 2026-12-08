# Figure 1 A: the pathway sets PAS shifts. Each comparison contrast (female, male, treatment ×
# sex) lists the five sets with the smallest fgsea FDR in each direction (FDR <= 0.05, one set per
# group sharing a leading edge), sorted by NES; the last block lists six MitoCarta sets, grouped by
# the contrast that chose them. Every row is drawn in all three contrasts, ringed at FDR <= 0.05
# and boxed in the contrast that chose it, with its name to the right. Left of the grid: its fibre
# r, its FDR under models B and C, and the share of the set in the leading edge of the contrast
# that chose it. Bars under the grid count each contrast's distinct significant sets by direction
# and database.
source(here::here("00_Setup", "Shared_functions", "figures.R"))

inputs <- c(
  enrichment = output_path("02_Statistics", "03_Enrichment", "enrichment.rds"),
  sensitivity = output_path("02_Statistics", "05_Sensitivity", "sensitivity.rds")
)
enr <- readRDS(inputs[["enrichment"]])

rows <- contrast_rows(enr, readRDS(inputs[["sensitivity"]]))
drawn <- contrast_trait_grid(
  enr, rows, "Pathways Shifted by PAS",
  "fgsea; 5 up and 5 down per contrast; box: chosen in",
  blocks = "Contrast", row_labels = FALSE
)
counts <- column_counts(enr)

list(
  plot = list(
    side = side_grid(rows, row_labels = FALSE),
    edges = edge_bars(rows),
    grid = drawn$grid + scale_y_discrete(position = "right") + theme_key() + theme(
      axis.text.x = element_blank(),
      axis.text.y.right = ggtext::element_markdown(size = pt("dense"), colour = "grey10"),
      plot.margin = margin(1.5, 0, 0, 1.5)
    ),
    bars = column_count_bars(counts, drawn$columns)
  ),
  data = list(
    rows = transmute(rows,
      block = as.character(block), set = term, collection, label, chosen_in = contrast,
      universe, NES, fdr = padj, fibre_r, fibre_p = p_fibre, fdr_B, fdr_C, fdr_bc,
      in_figure_3 = term %in% figure_3_rows(rows)$term
    ),
    cells = transmute(drawn$cells,
      block = as.character(block), set = term, collection, universe, contrast, NES, fdr, shown,
      selected = paste(term, column) %in% paste(rows$term, rows$key)
    ),
    counts = semi_join(counts, drawn$columns, by = c(column = "key"))
  ),
  rows = nrow(rows)
)
