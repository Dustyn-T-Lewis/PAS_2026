# Complexes: the CORUM complexes and MitoCarta pathways that a contrast shows (01_Fit's
# shown flag: singscore p <= 0.05, one set per group of overlapping sets), against the three
# contrasts and against each trait within each sex (association within sex and treatment, adjusted
# for the surrogate variable), in the pathway grid. Dot fill: r-equivalent of the limma t, so
# contrasts and traits share one scale; area: -log10 p; ring: BH FDR <= 0.05 over every scored set
# in the universe. Rows sit in two blocks, CORUM then MitoCarta, each ordered by female
# r-equivalent; labels give the measured members.
source(here::here("00_Setup", "Shared_functions", "helpers.R"))

inputs <- c(fit = output_path("02_Statistics", "01_Fit", "fit.rds"))
fit <- readRDS(inputs[["fit"]])
BLOCKS <- c(complex = "CORUM", MitoCarta = "MitoCarta")
TONES <- c(SEX_TRAIT_TONES, set_names(names(BLOCKS), BLOCKS))
SHADES <- scales::alpha(c(complex = "grey94", MitoCarta = "grey90"), 0.5)
ROW_MM <- 7

in_scope <- \(x) filter(x, level == "complex" | collection == "MitoCarta")
contrasts <- in_scope(fit$score_contrasts)
shown <- contrasts |>
  filter(any(shown & contrast %in% COMPARISON_CONTRASTS), .by = feature) |>
  filter(contrast == SEX_CONTRASTS[["female"]]) |>
  mutate(key = if_else(level == "complex", "complex", "MitoCarta")) |>
  arrange(match(key, names(BLOCKS)), r_equiv)
rows <- transmute(shown,
  block = factor(BLOCKS[key], BLOCKS), term = feature,
  label = sprintf("%s (%d)", set_label(str_remove(feature, "_\\d+$"), 40), members),
  shade = unname(SHADES[key])
)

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
      section = names(SEX_TRAIT_TONES)[match(sex, SEX_NAMES)], column = TRAIT_SHORT[phenotype],
      r_equiv, P.Value, adj.P.Val
    )
) |>
  mutate(
    section = factor(section, c("Contrast", names(SEX_TRAIT_TONES))),
    column = factor(column, c(CONTRAST_SHORT, TRAIT_SHORT))
  ) |>
  inner_join(select(rows, feature = term, block, label), by = "feature") |>
  arrange(match(feature, rows$term), section, column) |>
  mutate(column_block = as.character(section), id = paste(section, column))
grid <- pathway_grid(
  transmute(cells,
    term = feature, column = id, value = r_equiv, p = P.Value, sig = adj.P.Val <= ALPHA
  ),
  rows, distinct(cells, label = as.character(column), column = id, column_block),
  subtitle = sprintf(
    paste(
      "Singscore p ≤ %s in a contrast, one per overlapping group; (n): measured members;",
      "area: p; ring: FDR ≤ 0.05"
    ),
    ALPHA
  ),
  tones = TONES,
  fill_name = "r-equivalent", fill_limit = 1, fill_breaks = c(-1, 0, 1), size_name = "p",
  column_mm = 8.5, row_mm = ROW_MM
)

list(
  plot = grid,
  data = cells |>
    left_join(select(shown, feature, members), by = "feature") |>
    transmute(
      block = as.character(block), set = feature, label, members, column_block,
      column = as.character(column), r_equiv, p = P.Value, fdr = adj.P.Val
    ),
  height_mm = grid_body_mm(rows, row_mm = ROW_MM) + 45
)
