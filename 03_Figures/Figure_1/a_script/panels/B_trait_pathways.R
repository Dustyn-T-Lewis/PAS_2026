# Figure 1 B: the pathway sets that follow each trait within each sex: fgsea on the protein-trait
# association t (group means and sv1 fitted), FDR <= 0.05 and kept by fgsea::collapsePathways, up
# to three per sex per trait by FDR, sets panel A lists passed over. Every row is drawn at every
# trait in both sexes, ringed at FDR <= 0.05 and boxed at the trait that chose it. A name is bold
# where the set's singscore follows that trait across mice (01_Fit, p <= 0.05). Bars under the
# grid count each trait's distinct significant sets, on panel A's scale. An association is
# co-movement across mice of one group and says nothing about what PAS did.
source(here::here("00_Setup", "Shared_functions", "figures.R"))

inputs <- c(
  enrichment = output_path("02_Statistics", "03_Enrichment", "enrichment.rds"),
  sensitivity = output_path("02_Statistics", "05_Sensitivity", "sensitivity.rds")
)
enr <- readRDS(inputs[["enrichment"]])
ROWS_PER_SEX <- 3

panel_a <- contrast_rows(enr, readRDS(inputs[["sensitivity"]]))
rows <- bold_confirmed(trait_rows(enr, ROWS_PER_SEX, skip = panel_a$term))
drawn <- contrast_trait_grid(
  enr, rows, "Pathways That Track the Traits",
  sprintf(
    "≤ %d per sex per trait, none from A<br>bold: singscore p ≤ %s; box: chosen in",
    ROWS_PER_SEX, ALPHA
  ),
  blocks = TRAIT_BLOCKS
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
    rows = transmute(rows,
      block = as.character(block), set = term, collection, label, sex, phenotype, universe, NES,
      fdr = padj, score_p, fibre_r, fibre_p = p_fibre
    ),
    cells = transmute(drawn$cells,
      block = as.character(block), set = term, collection, universe, sex, phenotype, NES, fdr,
      shown, selected = paste(term, column) %in% paste(rows$term, rows$key)
    ),
    counts = semi_join(counts, drawn$columns, by = c(column = "key"))
  ),
  rows = nrow(rows),
  rows_per_sex = ROWS_PER_SEX
)
