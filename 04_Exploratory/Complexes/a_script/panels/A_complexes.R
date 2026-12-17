# Complexes: the CORUM complexes and MitoCarta pathways whose singscore differs in a comparison
# contrast (01_Fit, p <= 0.05), against the three contrasts and against each trait within each sex
# (association within sex and treatment, adjusted for the surrogate variable), in the pathway grid.
# Dot fill: r-equivalent of the limma t, so contrasts and traits share one scale; area: -log10 p;
# ring: BH FDR <= 0.05 within the universe and collection. Rows sit in two blocks, CORUM then
# MitoCarta, each ordered by female r-equivalent; labels give the measured members.
source(here::here("00_Setup", "Shared_functions", "figures.R"))

fit <- readRDS(output_path("02_Statistics", "01_Fit", "fit.rds"))
in_scope <- \(x) filter(x, level == "complex" | collection == "MitoCarta")
contrasts <- in_scope(fit$score_contrasts)
associations <- in_scope(fit$score_associations)
shown <- contrasts |>
  filter(any(P.Value <= ALPHA), .by = feature) |>
  filter(contrast == SEX_CONTRASTS[["female"]]) |>
  mutate(
    block = factor(if_else(level == "complex", "CORUM", "MitoCarta"), c("CORUM", "MitoCarta"))
  ) |>
  arrange(block, r_equiv)
rows <- transmute(shown,
  block,
  term = feature,
  label = sprintf("%s (%d)", short_name(str_remove(feature, "_\\d+$")), members),
  shade = row_shade(block)
) |>
  # Complexes that share a name and size keep their CORUM ID.
  mutate(label = if_else(
    label %in% label[duplicated(label)], paste0(label, ", ID ", str_extract(term, "\\d+$")), label
  ))

cells <- bind_rows(
  contrasts |>
    transmute(
      feature,
      section = "Contrast", column = CONTRAST_SHORT[contrast], r_equiv, P.Value, adj.P.Val
    ),
  associations |>
    transmute(
      feature,
      section = TRAIT_BLOCKS[sex], column = TRAIT_SHORT[phenotype],
      r_equiv, P.Value, adj.P.Val
    )
) |>
  mutate(
    section = factor(section, COLUMN_BLOCKS),
    column = factor(column, c(CONTRAST_SHORT, TRAIT_SHORT))
  ) |>
  inner_join(select(rows, feature = term, block, label), by = "feature") |>
  arrange(match(feature, rows$term), section, column) |>
  mutate(column_block = as.character(section), id = paste(section, column))
columns <- distinct(cells, id, column, column_block)
columns <- grid_columns(set_names(columns$id, columns$column), columns$column_block)
grid <- dot_grid(
  cells |>
    left_join(select(rows, feature = term, shade), by = "feature") |>
    transmute(
      column = factor(id, columns$key), column_block = factor(column_block, COLUMN_BLOCKS),
      row = factor(label, rev(rows$label)), block, shade, value = r_equiv, p = P.Value,
      sig = adj.P.Val <= ALPHA
    ),
  columns, "Complexes and MitoCarta Pathways",
  sprintf(
    "Singscore p ≤ %s in a contrast; (n): measured members; area: p; ring: %s", ALPHA, SIG_LABEL
  ),
  "r-equivalent", 1, "p"
)

list(
  plot = grid,
  data = cells |>
    left_join(select(shown, feature, members), by = "feature") |>
    transmute(
      block = as.character(block), set = feature, label, members, column_block,
      column = as.character(column), r_equiv, p = P.Value, fdr = adj.P.Val
    ),
  full = map(list(score_contrasts = contrasts, score_associations = associations), \(x) {
    rename(x, set = feature)
  })
)
