# Figure 1 B: the pathway sets that follow each trait within a sex: fgsea on the protein-trait
# association t (group means and sv1 fitted), FDR <= 0.05 and kept by fgsea::collapsePathways, per
# trait the three that rise with it and the three that fall, by FDR over both sexes, sets panel A
# lists passed over. Every row is drawn at every trait in both sexes, ringed at FDR <= 0.05 and
# boxed at the trait and sex that chose it. Bars under the
# grid count each trait's distinct significant sets, on panel A's scale. An association is
# co-movement across mice of one group and says nothing about what PAS did.
source(here::here("03_Figures", "Figure_1", "a_script", "pathway_rows.R"))

inputs <- c(enrichment = output_path("02_Statistics", "03_Enrichment", "enrichment.rds"))
enr <- readRDS(inputs[["enrichment"]])

rows <- trait_rows(enr, skip = contrast_rows(enr)$term)
drawn <- contrast_trait_grid(
  enr, rows, "Pathways That Track the Traits",
  sprintf(
    "%d up, %d down per trait, none from A<br>box: the trait and sex that chose the row",
    TRAIT_ROWS, TRAIT_ROWS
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
  rows_each_way = TRAIT_ROWS
)
