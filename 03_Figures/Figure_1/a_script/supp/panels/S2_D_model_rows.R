# Supplementary Figure 2 D: the Figure 1 panel A rows under models A, B and C: each set's fgsea NES
# and FDR in each contrast and model (05_Sensitivity), FDR <= 0.05 ringed. Right of the grid, each
# row's r with the pellet's contractile content (03_Enrichment's fibre r); a contraction set
# follows it by construction.
source(here::here("00_Setup", "Shared_functions", "figures.R"))

inputs <- c(
  enrichment = output_path("02_Statistics", "03_Enrichment", "enrichment.rds"),
  sensitivity = output_path("02_Statistics", "05_Sensitivity", "sensitivity.rds")
)
sens <- readRDS(inputs[["sensitivity"]])
rows <- contrast_rows(readRDS(inputs[["enrichment"]]), sens)
MODELS <- names(MODEL_NAMES)

cells <- sens$model_fgsea |>
  semi_join(rows, by = c("term", "universe")) |>
  mutate(column = paste(contrast, model))
keys <- expand_grid(contrast = COMPARISON_CONTRASTS, model = MODELS)
columns <- grid_columns(
  set_names(paste(keys$contrast, keys$model), keys$model), CONTRAST_NAMES[keys$contrast]
)

grid <- dot_grid(
  cells |>
    inner_join(select(rows, term, row, block, shade), by = "term") |>
    transmute(
      column = factor(column, columns$key),
      column_block = factor(CONTRAST_NAMES[contrast], CONTRAST_NAMES), row, block, shade,
      value = NES, p = padj, sig = padj <= ALPHA
    ),
  columns, "Figure 1 Rows Under Models A, B and C",
  sprintf("Columns: model within contrast; ring: %s in that model", SIG_LABEL), "NES", 3, "FDR"
) +
  theme(axis.text.x = element_text(angle = 0, hjust = 0.5))
plot <- wrap_plots(
  grid, # Each cell prints its r, so the column needs no key.
  side_grid(select(rows, -fdr_bc), row_labels = FALSE) + theme(legend.position = "none"),
  widths = c(nrow(columns), 1.6)
)

list(
  plot = plot,
  data = cells |>
    left_join(select(rows, term, block), by = "term") |>
    transmute(
      block = as.character(block), set = term, universe, contrast, model, NES,
      fdr = padj
    )
)
