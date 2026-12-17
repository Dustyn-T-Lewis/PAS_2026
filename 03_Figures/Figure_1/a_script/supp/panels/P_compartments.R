# S1 Figure P: the GO Slim cellular compartments, fgsea per contrast in the full
# proteome, BH across the compartments (03_Enrichment), in the pathway grid; rows ordered by the
# female NES, FDR <= 0.05 ringed.
source(here::here("00_Setup", "Shared_functions", "figures.R"))

enrichment <- readRDS(output_path("02_Statistics", "03_Enrichment", "enrichment.rds"))
compartments <- enrichment$compartments
rows <- compartments |>
  filter(contrast == SEX_CONTRASTS[["female"]]) |>
  arrange(desc(NES)) |>
  transmute(
    block = factor("GO Slim"), term = set, label = short_name(set), row = factor(label, rev(label)),
    shade = row_shade(block)
  )

grid <- contrast_grid(
  compartments |>
    inner_join(select(rows, set = term, row, block, shade), by = "set") |>
    transmute(contrast, row, block, shade, value = NES, p = padj, sig = padj <= ALPHA),
  "Cellular Compartments", paste("GO Slim, fgsea, full proteome; ring:", SIG_LABEL),
  "NES", 3, "FDR"
)

list(
  plot = grid,
  data = compartments |>
    left_join(select(rows, set = term, label), by = "set") |>
    transmute(set, label, contrast, NES, fdr = padj)
)
