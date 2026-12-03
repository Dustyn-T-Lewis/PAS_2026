# Supplementary Figure 2 D: the Figure 1 rows under models A, B and C: each set's fgsea NES and FDR
# in each contrast and model (05_Sensitivity), FDR <= 0.05 ringed, rows as in Figure 1.
source(here::here("00_Setup", "Shared_functions", "figures.R"))

inputs <- c(
  enrichment = output_path("02_Statistics", "03_Enrichment", "enrichment.rds"),
  sensitivity = output_path("02_Statistics", "05_Sensitivity", "sensitivity.rds")
)
sens <- readRDS(inputs[["sensitivity"]])
rows <- contrast_rows(readRDS(inputs[["enrichment"]]), sens)
MODELS <- names(MODEL_NAMES)
# Rows and columns sized to fill the A4 page the panel has to itself.
ROW_MM <- 8

cells <- sens$model_fgsea |>
  semi_join(rows, by = c("term", "universe")) |>
  mutate(column = paste(contrast, model))
columns <- expand_grid(contrast = COMPARISON_CONTRASTS, model = MODELS) |>
  transmute(column = paste(contrast, model), column_block = CONTRAST_SHORT[contrast], label = model)

plot <- pathway_grid(
  transmute(cells, term, column, value = NES, p = padj, sig = padj <= ALPHA),
  select(rows, block, term, label, collection, shade), columns,
  title = "Figure 1 rows under models A, B and C",
  subtitle = "Columns: model within contrast; ring: FDR ≤ 0.05 in that model", tones = BLOCK_KEYS,
  column_mm = 11, row_mm = ROW_MM
) +
  theme(axis.text.x = element_text(angle = 0, hjust = 0.5))

list(
  plot = plot,
  data = cells |>
    left_join(select(rows, term, block), by = "term") |>
    transmute(
      block = as.character(block), set = term, universe, contrast, model, NES,
      fdr = padj
    ),
  height_mm = grid_body_mm(rows, row_mm = ROW_MM) + 25
)
