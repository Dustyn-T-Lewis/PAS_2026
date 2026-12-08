# Figure 1 A: the pathway sets PAS shifts. Each comparison contrast (female, male, treatment ×
# sex) lists the five sets with the smallest fgsea FDR in each direction (FDR <= 0.05, one set per
# test, kept by fgsea::collapsePathways), sorted by NES; the last block lists six MitoCarta sets, grouped by
# the contrast that chose them. Every row is drawn in all three contrasts, ringed at FDR <= 0.05
# and boxed in the contrast that chose it. Right of the grid: the mouse-level p of the set's
# singscore at that contrast (01_Fit), and the share of the set in its leading edge there. Bars
# under the grid count each contrast's distinct significant sets by direction and database. The
# sheet also carries each row's fibre r and model B and C FDRs, which Supplementary Figure 2D
# draws.
source(here::here("00_Setup", "Shared_functions", "figures.R"))

inputs <- c(
  enrichment = output_path("02_Statistics", "03_Enrichment", "enrichment.rds"),
  sensitivity = output_path("02_Statistics", "05_Sensitivity", "sensitivity.rds")
)
enr <- readRDS(inputs[["enrichment"]])

rows <- contrast_rows(enr, readRDS(inputs[["sensitivity"]]))
drawn <- contrast_trait_grid(
  enr, rows, "Pathways Shifted by PAS", "fgsea; 5 up and 5 down per contrast; box: chosen in",
  blocks = "Contrast"
)
counts <- column_counts(enr)

list(
  plot = list(
    grid = drawn$grid + theme_key() + theme(
      axis.text.x = element_blank(), plot.margin = margin(1.5, 0, 0, 1.5)
    ),
    side = score_dots(rows),
    edges = edge_bars(rows),
    bars = column_count_bars(counts, drawn$columns)
  ),
  data = list(
    rows = transmute(rows,
      block = as.character(block), set = term, collection, label, chosen_in = contrast,
      universe, NES, fdr = padj, score_p, fibre_r, fibre_p = p_fibre, fdr_B, fdr_C, fdr_bc,
      in_figure_2 = term %in% confirmed_rows(rows)$term
    ),
    cells = transmute(drawn$cells,
      block = as.character(block), set = term, collection, universe, contrast, NES, fdr, shown,
      selected = paste(term, column) %in% paste(rows$term, rows$key)
    ),
    counts = semi_join(counts, drawn$columns, by = c(column = "key"))
  ),
  rows = nrow(rows)
)
