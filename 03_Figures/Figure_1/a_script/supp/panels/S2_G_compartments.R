# Supplementary Figure 2 G: the GO Slim cellular compartments, fgsea per contrast in the full
# proteome, BH across the compartments (03_Enrichment), in the pathway grid; rows ordered by the
# female NES, FDR <= 0.05 ringed.
source(here::here("00_Setup", "Shared_functions", "figures.R"))

inputs <- c(enrichment = output_path("02_Statistics", "03_Enrichment", "enrichment.rds"))
compartments <- readRDS(inputs[["enrichment"]])$compartments
rows <- compartments |>
  filter(contrast == SEX_CONTRASTS[["female"]]) |>
  arrange(desc(NES)) |>
  transmute(
    block = factor("GO Slim"), term = set, label = short_name(set), row = factor(label, rev(label)),
    shade = row_shade(block)
  )
columns <- grid_columns(set_names(COMPARISON_CONTRASTS, CONTRAST_SHORT), "Contrast")

grid <- dot_grid(
  compartments |>
    inner_join(select(rows, set = term, row, block, shade), by = "set") |>
    transmute(
      column = factor(contrast, columns$key), column_block = factor("Contrast"), row, block,
      shade, value = NES, p = padj, sig = padj <= ALPHA
    ),
  columns, "Cellular Compartments", paste("GO Slim, fgsea, full proteome; ring:", SIG_LABEL),
  "NES", 3, "FDR"
)

list(
  plot = grid,
  data = compartments |>
    left_join(select(rows, set = term, label), by = "set") |>
    transmute(set, label, contrast, NES, fdr = padj)
)
