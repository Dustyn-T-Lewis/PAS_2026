# Supplementary Figure 3: Figure 2's grid at greater depth, up to four sets per sex per trait with
# Figure 1's sets kept, each drawn in the three contrasts and at every trait in both sexes, ringed
# at FDR <= 0.05, each row boxed in the trait column that chose it, with its fibre r beside it.
source(here::here("00_Setup", "Shared_functions", "figures.R"))

inputs <- c(enrichment = output_path("02_Statistics", "03_Enrichment", "enrichment.rds"))
enr <- readRDS(inputs[["enrichment"]])
ROWS_PER_SEX <- 4

rows <- trait_rows(enr, ROWS_PER_SEX)
drawn <- contrast_trait_grid(
  enr, rows, "Pathways That Track the Phenotypes, Full Grid",
  sprintf(
    "Up to %d sets per sex per trait, Figure 1 sets kept; ring: FDR ≤ %s; box: chosen in<br>%s",
    ROWS_PER_SEX, ALPHA, database_key(intersect(names(DATABASE_COLOURS), rows$collection))
  ),
  row_labels = FALSE
)
cells <- drawn$cells |>
  left_join(select(rows, term, chosen_sex = sex), by = "term") |>
  mutate(selected = shown & !is.na(phenotype) & block == TRAIT_SHORT[phenotype])

list(
  plot = list(
    side = side_grid(rows),
    grid = drawn$grid + theme_key() + theme(plot.margin = margin(1.5, 0, 0, 1.5))
  ),
  data = list(
    rows = transmute(rows,
      block = as.character(block), set = term, collection, label, chosen_in = code, universe, NES,
      fdr = padj, fibre_r, fibre_p = p_fibre
    ),
    cells = transmute(cells,
      block = as.character(block), set = term, collection, universe, contrast, sex, phenotype,
      NES, fdr, shown, selected, chosen_sex
    )
  ),
  rows_per_sex = ROWS_PER_SEX
)
