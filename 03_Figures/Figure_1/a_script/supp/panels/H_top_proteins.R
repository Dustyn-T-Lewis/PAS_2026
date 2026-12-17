# S1 Figure H: the proteins each comparison contrast ranks highest by Π (p raised to
# the absolute log2 FC, Π <= 0.05), up to ten a contrast, each protein under the contrast where its
# Π is smallest, drawn in all three contrasts (01_Fit, full proteome). Fill: log2 FC; area: -log10
# p; ring: FDR <= 0.05; box: the contrast that chose the row. The label gives the mice detected in
# vehicle and PAS of five.
source(here::here("03_Figures", "Figure_1", "a_script", "pathway_rows.R"))

proteins <- readRDS(output_path("02_Statistics", "01_Fit", "fit.rds"))$protein_contrasts |>
  filter(universe == "full", contrast %in% COMPARISON_CONTRASTS)
ROWS_PER_BLOCK <- 10
rows <- proteins |>
  filter(pi_score <= ALPHA) |>
  slice_min(pi_score, by = feature, with_ties = FALSE) |>
  arrange(factor(contrast, COMPARISON_CONTRASTS), pi_score) |>
  slice_head(n = ROWS_PER_BLOCK, by = contrast) |>
  mutate(
    block = factor(CONTRAST_SHORT[contrast], CONTRAST_SHORT), term = feature,
    counts = if_else(
      contrast == "treatment_by_sex",
      sprintf("F %d/%d, M %d/%d", detected_VEH_F, detected_PAS_F, detected_VEH_M, detected_PAS_M),
      sprintf(
        "%d/%d", if_else(contrast == "PAS_vs_VEH_female", detected_VEH_F, detected_VEH_M),
        if_else(contrast == "PAS_vs_VEH_female", detected_PAS_F, detected_PAS_M)
      )
    ),
    gene = if_else(gene %in% gene[duplicated(gene)], paste(gene, feature), gene),
    label = sprintf("%s (%s)", gene, counts), row = sprintf("*%s* (%s)", gene, counts),
    shade = row_shade(block)
  ) |>
  mutate(row = factor(row, rev(row)))
cells <- proteins |>
  filter(feature %in% rows$term) |>
  left_join(select(rows, term, block, chose = contrast), by = c(feature = "term"))
grid <- contrast_grid(
  cells |>
    inner_join(select(rows, feature = term, row, shade), by = "feature") |>
    transmute(contrast, row, block, shade, value = logFC, p = P.Value, sig = adj.P.Val <= ALPHA),
  "Top Proteins per Contrast",
  sprintf(
    "≤ %d per contrast by Π ≤ %s; area: p; ring: FDR ≤ %s", ROWS_PER_BLOCK, ALPHA, ALPHA
  ),
  "log2 FC", 1.5, "p",
  chosen = distinct(rows, block, key = contrast, row)
)

list(
  plot = grid,
  data = cells |>
    transmute(
      block = as.character(block), feature, gene, contrast, logFC, p = P.Value, fdr = adj.P.Val,
      pi = pi_score, detected_VEH_F, detected_PAS_F, detected_VEH_M, detected_PAS_M
    ),
  rows_per_block = ROWS_PER_BLOCK
)
