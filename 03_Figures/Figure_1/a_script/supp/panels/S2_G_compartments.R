# Supplementary Figure 2 G: the GO Slim cellular compartments, fgsea per contrast in the full
# proteome, BH across the compartments (03_Enrichment), in the pathway grid; rows ordered by the
# female NES, FDR <= 0.05 ringed.
source(here::here("00_Setup", "Shared_functions", "helpers.R"))

inputs <- c(enrichment = output_path("02_Statistics", "03_Enrichment", "enrichment.rds"))
compartments <- readRDS(inputs[["enrichment"]])$compartments
rows <- compartments |>
  filter(contrast == SEX_CONTRASTS[["female"]]) |>
  arrange(desc(NES)) |>
  transmute(
    block = factor("GO Slim"), term = set, label = set_label(set, 40),
    shade = scales::alpha("grey94", 0.5)
  )

grid <- pathway_grid(
  transmute(compartments,
    term = set, column = contrast, value = NES, p = padj, sig = padj <= ALPHA
  ),
  rows,
  tibble(
    column = COMPARISON_CONTRASTS, column_block = "Contrast",
    label = CONTRAST_SHORT[COMPARISON_CONTRASTS]
  ),
  title = "Cellular compartments",
  subtitle = "GO Slim, fgsea, full proteome; ring: FDR ≤ 0.05",
  tones = c(Contrast = "Contrast", `GO Slim` = "GO Slim"), column_mm = 10, row_mm = 7.5
)

list(
  plot = grid,
  data = compartments |>
    left_join(select(rows, set = term, label), by = "set") |>
    transmute(set, label, contrast, NES, fdr = padj)
)
