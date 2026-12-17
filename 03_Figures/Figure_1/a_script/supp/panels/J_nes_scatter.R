# S1 Figure J: the female against the male fgsea NES of every Hallmark set and GO Slim compartment
# in the full proteome (03_Enrichment), drawn by enrichVolcano; the two collections cover the
# cell's processes and places without the nested GO terms that would repeat each other.
source(here::here("00_Setup", "Shared_functions", "figures.R"))

enrichment <- readRDS(output_path("02_Statistics", "03_Enrichment", "enrichment.rds"))

sets <- bind_rows(
  filter(enrichment$results, universe == "full", collection == "Hallmark"),
  mutate(enrichment$compartments, term = set, collection = "GO Slim")
) |>
  filter(contrast %in% SEX_CONTRASTS) |>
  transmute(
    contrast = CONTRAST_NAMES[contrast],
    database = collection, pathway = term, pval = p, padj, NES, size, leadingEdge = leading_edge
  )

plot <- sets |>
  enrichVolcano::as_enrichment(enrichment_test = "fgsea") |>
  enrichVolcano::plot_scatter(
    x = "Female", y = "Male", label_n = 10, labels = short_name, theme = EV_THEME
  ) +
  labs(title = "Female and Male Pathway Responses")

list(
  plot = plot,
  data = select(sets, contrast, collection = database, set = pathway, NES, p = pval, fdr = padj)
)
