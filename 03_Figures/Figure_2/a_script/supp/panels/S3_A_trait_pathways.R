# Supplementary Figure 3: Figure 2's grid at greater depth, up to four sets per sex per trait with
# Figure 1's sets kept, each drawn in the three contrasts and at every trait in both sexes, ringed
# at FDR <= 0.05, each row boxed in the trait column that chose it, with its fibre r beside it.
source(here::here("00_Setup", "Shared_functions", "figures.R"))

inputs <- c(enrichment = output_path("02_Statistics", "03_Enrichment", "enrichment.rds"))
enr <- readRDS(inputs[["enrichment"]])
ROWS_PER_SEX <- 4
# The page is wide enough for most names on one line.
LABEL_WIDTH <- 62
ROW_MM <- 4.1

rows <- trait_rows(enr, ROWS_PER_SEX, label_width = LABEL_WIDTH)
drawn <- contrast_trait_cells(enr, rows$term) |>
  inner_join(select(rows, term, block, chosen_sex = sex), by = "term") |>
  arrange(block, match(term, rows$term)) |>
  mutate(selected = shown & !is.na(phenotype) & block == TRAIT_SHORT[phenotype])

list(
  plot = pathway_grid(
    transmute(drawn, term, column, value = NES, p = fdr, sig = fdr <= ALPHA), rows,
    distinct(drawn, column, column_block, label),
    title = "Pathways that track the phenotypes, full grid",
    subtitle = sprintf(
      paste(
        "Up to %d sets per sex per trait, Figure 1 sets kept; shade: the sex that chose the row;",
        "box: its trait"
      ),
      ROWS_PER_SEX
    ),
    tones = SEX_TRAIT_TONES, chosen = distinct(rows, block, column = key, term), column_mm = 6.4,
    row_mm = ROW_MM, side_columns = TRUE
  ),
  data = list(
    rows = transmute(rows,
      block = as.character(block), set = term, collection, label, chosen_in = code, universe, NES,
      fdr = padj, fibre_r, fibre_p = p_fibre
    ),
    cells = transmute(drawn,
      block = as.character(block), set = term, collection, universe, contrast, sex, phenotype,
      NES, fdr, shown, selected, chosen_sex
    )
  ),
  rows_per_sex = ROWS_PER_SEX
)
