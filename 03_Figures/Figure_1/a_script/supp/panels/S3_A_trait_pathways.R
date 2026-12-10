# Supplementary Figure 3: Figure 1 panel B at greater depth, per trait the four sets that rise
# with it and the four that fall, panel A's sets kept, each drawn in the three contrasts and at
# every trait in both sexes, ringed at FDR <= 0.05 and boxed in the trait column that chose it.
source(here::here("00_Setup", "Shared_functions", "figures.R"))

inputs <- c(enrichment = output_path("02_Statistics", "03_Enrichment", "enrichment.rds"))
enr <- readRDS(inputs[["enrichment"]])
ROWS_EACH_WAY <- 4

rows <- trait_rows(enr, ROWS_EACH_WAY)
drawn <- contrast_trait_grid(
  enr, rows, "Pathways That Track the Traits, Full Grid",
  sprintf(
    "%d up, %d down per trait, panel A sets kept; box: the trait and sex that chose the row<br>%s",
    ROWS_EACH_WAY, ROWS_EACH_WAY, database_key(intersect(names(DATABASE_COLOURS), rows$collection))
  )
)

list(
  plot = drawn$grid + theme_key(),
  data = list(
    rows = transmute(rows,
      block = as.character(block), set = term, collection, label, chosen_in = code, universe, NES,
      fdr = padj, score_p, fibre_r, fibre_p = p_fibre
    ),
    cells = transmute(drawn$cells,
      block = as.character(block), set = term, collection, universe, contrast, sex, phenotype,
      NES, fdr, shown, selected = paste(term, column) %in% paste(rows$term, rows$key)
    )
  ),
  rows_each_way = ROWS_EACH_WAY
)
