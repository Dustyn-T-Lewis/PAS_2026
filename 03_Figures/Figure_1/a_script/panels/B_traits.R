# Figure 1 B: panel A's rows against each trait within each sex: fgsea on the protein-trait
# association t (group means and sv1 fitted), ringed at FDR <= 0.05. An association is co-movement
# across mice of one group and says nothing about what PAS did. Bars under the grid count each
# trait's distinct significant sets by direction and database, on panel A's scale.
source(here::here("00_Setup", "Shared_functions", "figures.R"))

inputs <- c(
  enrichment = output_path("02_Statistics", "03_Enrichment", "enrichment.rds"),
  sensitivity = output_path("02_Statistics", "05_Sensitivity", "sensitivity.rds")
)
enr <- readRDS(inputs[["enrichment"]])

rows <- contrast_rows(enr, readRDS(inputs[["sensitivity"]]))
drawn <- contrast_trait_grid(
  enr, rows, "The Same Pathways at Each Trait",
  sprintf("fgsea on the trait association within each sex; ring: FDR ≤ %s", ALPHA),
  blocks = TRAIT_BLOCKS, row_labels = FALSE
)
counts <- column_counts(enr)

list(
  plot = list(
    grid = drawn$grid + theme_key() + theme(
      axis.text.x = element_blank(), plot.margin = margin(1.5, 0, 0, 1.5)
    ),
    bars = column_count_bars(counts, drawn$columns)
  ),
  data = list(
    cells = transmute(drawn$cells,
      block = as.character(block), set = term, collection, universe, sex, phenotype, NES, fdr,
      shown
    ),
    counts = semi_join(counts, drawn$columns, by = c(column = "key"))
  )
)
