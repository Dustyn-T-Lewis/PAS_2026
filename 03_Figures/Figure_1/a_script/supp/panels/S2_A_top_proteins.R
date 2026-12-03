# Supplementary Figure 2 A: the proteins each comparison contrast ranks highest by Π (p raised to
# the absolute log2 FC, Π <= 0.05), up to ten a contrast, each listed once, drawn in all three
# contrasts (01_Fit, full proteome). Fill: log2 FC; area: -log10 p; ring: FDR <= 0.05; box: the
# contrast that chose the row. The label gives the mice detected in vehicle and PAS of five; a
# cross beside the cell that chose the row marks a compared group detected in fewer than three of
# its five mice.
source(here::here("00_Setup", "Shared_functions", "figures.R"))

inputs <- c(fit = output_path("02_Statistics", "01_Fit", "fit.rds"))
proteins <- readRDS(inputs[["fit"]])$protein_contrasts |>
  filter(universe == "full", contrast %in% COMPARISON_CONTRASTS)
ROWS_PER_BLOCK <- 10
MIN_DETECTED <- 3
# Sized to fill the page height beside panel b.
ROW_MM <- 5.9
SHADES <- scales::alpha(contrast_tone("fill"), 0.5)
# The groups each contrast compares.
COMPARED <- list(
  PAS_vs_VEH_female = c("VEH_F", "PAS_F"), PAS_vs_VEH_male = c("VEH_M", "PAS_M"),
  treatment_by_sex = FIGURE_GROUPS
)

rows <- proteins |>
  filter(pi_score <= ALPHA) |>
  arrange(factor(contrast, COMPARISON_CONTRASTS), pi_score) |>
  mutate(block = factor(CONTRAST_SHORT[contrast], CONTRAST_SHORT), term = feature) |>
  list_once(ROWS_PER_BLOCK) |>
  mutate(
    counts = if_else(
      contrast == "treatment_by_sex",
      sprintf("F %d/%d, M %d/%d", detected_VEH_F, detected_PAS_F, detected_VEH_M, detected_PAS_M),
      sprintf(
        "%d/%d", if_else(contrast == "PAS_vs_VEH_female", detected_VEH_F, detected_VEH_M),
        if_else(contrast == "PAS_vs_VEH_female", detected_PAS_F, detected_PAS_M)
      )
    ),
    gene = if_else(gene %in% gene[duplicated(gene)], paste(gene, feature), gene),
    label = sprintf("%s (%s)", gene, counts),
    shade = unname(SHADES[contrast])
  )
cells <- proteins |>
  filter(feature %in% rows$term) |>
  left_join(select(rows, term, block, chose = contrast), by = c(feature = "term"))
low <- cells |>
  filter(contrast == chose) |>
  pivot_longer(starts_with("detected_"),
    names_to = "group", names_prefix = "detected_", values_to = "mice"
  ) |>
  filter(map2_lgl(group, contrast, \(g, cn) g %in% COMPARED[[cn]]), mice < MIN_DETECTED) |>
  distinct(term = feature, column = contrast, block) |>
  mutate(column_block = "Contrast")

grid <- pathway_grid(
  transmute(cells,
    term = feature, column = contrast, value = logFC, p = P.Value, sig = adj.P.Val <= ALPHA
  ),
  select(rows, block, term, label, shade),
  tibble(
    column = COMPARISON_CONTRASTS, column_block = "Contrast",
    label = CONTRAST_SHORT[COMPARISON_CONTRASTS]
  ),
  title = "Top proteins per contrast",
  subtitle = sprintf(
    "≤ %d per contrast by Π ≤ %s; area: p; ring: FDR ≤ %s", ROWS_PER_BLOCK, ALPHA, ALPHA
  ),
  tones = BLOCK_KEYS, chosen = distinct(rows, block, column = contrast, term),
  fill_name = "log2 FC",
  fill_limit = 1.5, fill_breaks = c(-1.5, 0, 1.5), size_name = "p",
  column_mm = 12, row_mm = ROW_MM
) +
  geom_point(aes(column, term), low,
    shape = 4, size = 1, stroke = 0.35, colour = "grey15", position = position_nudge(x = 0.32)
  )

list(
  plot = grid,
  data = cells |>
    transmute(
      block = as.character(block), feature, gene, contrast, logFC, p = P.Value, fdr = adj.P.Val,
      pi = pi_score, detected_VEH_F, detected_PAS_F, detected_VEH_M, detected_PAS_M,
      low_detection = paste(feature, contrast) %in% paste(low$term, low$column)
    ),
  height_mm = grid_body_mm(rows, row_mm = ROW_MM) + 25, rows_per_block = ROWS_PER_BLOCK,
  min_detected = MIN_DETECTED
)
