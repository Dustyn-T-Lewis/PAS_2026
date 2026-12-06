# Complexes: the CORUM complexes and MitoCarta pathways that a contrast shows (01_Fit's
# shown flag: singscore p <= 0.05, one set per group of overlapping sets), against the three
# contrasts and against each trait within each sex (association within sex and treatment, adjusted
# for the surrogate variable), in the pathway grid. Dot fill: r-equivalent of the limma t, so
# contrasts and traits share one scale; area: -log10 p; ring: BH FDR <= 0.05 over every scored set
# in the universe. Rows sit in two blocks, CORUM then MitoCarta, each ordered by female
# r-equivalent; labels give the measured members.
source(here::here("00_Setup", "Shared_functions", "figures.R"))

inputs <- c(fit = output_path("02_Statistics", "01_Fit", "fit.rds"))
fit <- readRDS(inputs[["fit"]])
BLOCKS <- c(complex = "CORUM", MitoCarta = "MitoCarta")

in_scope <- \(x) filter(x, level == "complex" | collection == "MitoCarta")
contrasts <- in_scope(fit$score_contrasts)
shown <- contrasts |>
  filter(any(shown & contrast %in% COMPARISON_CONTRASTS), .by = feature) |>
  filter(contrast == SEX_CONTRASTS[["female"]]) |>
  mutate(key = if_else(level == "complex", "complex", "MitoCarta")) |>
  arrange(match(key, names(BLOCKS)), r_equiv)
rows <- transmute(shown,
  block = factor(BLOCKS[key], BLOCKS), term = feature,
  label = sprintf("%s (%d)", short_name(str_remove(feature, "_\\d+$")), members),
  shade = row_shade(block)
) |>
  # Complexes that share a name and size keep their CORUM ID.
  mutate(label = if_else(
    label %in% label[duplicated(label)], paste0(label, ", ID ", str_extract(term, "\\d+$")), label
  ))

cells <- bind_rows(
  contrasts |>
    filter(contrast %in% COMPARISON_CONTRASTS) |>
    transmute(
      feature,
      section = "Contrast", column = CONTRAST_SHORT[contrast], r_equiv, P.Value, adj.P.Val
    ),
  in_scope(fit$score_associations) |>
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
columns <- distinct(cells, key = id, label = as.character(column), column_block) |>
  mutate(column_block = factor(column_block, COLUMN_BLOCKS), column = factor(key, key))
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
    paste(
      "Singscore p ≤ %s in a contrast, one per overlapping group; (n): measured members;",
      "area: p; ring: FDR ≤ 0.05"
    ),
    ALPHA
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
    )
)
