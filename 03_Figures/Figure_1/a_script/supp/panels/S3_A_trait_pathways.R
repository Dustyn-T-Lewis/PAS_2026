# Supplementary Figure 3: Figure 1 panel B at greater depth, up to four sets per sex per trait
# with panel A's sets kept, each drawn in the three contrasts and at every trait in both sexes,
# ringed at FDR <= 0.05 and boxed in the trait column that chose it; a name is bold where the
# set's singscore follows that trait across mice (01_Fit, p <= 0.05).
source(here::here("00_Setup", "Shared_functions", "figures.R"))

inputs <- c(enrichment = output_path("02_Statistics", "03_Enrichment", "enrichment.rds"))
enr <- readRDS(inputs[["enrichment"]])
ROWS_PER_SEX <- 4

rows <- bold_confirmed(trait_rows(enr, ROWS_PER_SEX))
drawn <- contrast_trait_grid(
  enr, rows, "Pathways That Track the Traits, Full Grid",
  sprintf(
    "≤ %d per sex per trait, panel A sets kept; bold: singscore p ≤ %s; box: chosen in<br>%s",
    ROWS_PER_SEX, ALPHA, database_key(intersect(names(DATABASE_COLOURS), rows$collection))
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
  rows_per_sex = ROWS_PER_SEX
)
