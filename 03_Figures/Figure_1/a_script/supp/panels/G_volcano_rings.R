# S1 Figure G: every full-proteome protein in each comparison contrast as a volcano (01_Fit) inside
# a ring of that contrast's Figure 1A pathways (03_Enrichment), drawn by enrichVolcano; proteins at
# FDR <= 0.05 named. Every protein is in S1 Table's protein_contrasts and every pathway in its
# contrast_fgsea, so the panel writes no sheet of its own.
source(here::here("03_Figures", "Figure_1", "a_script", "pathway_rows.R"))

fit <- readRDS(output_path("02_Statistics", "01_Fit", "fit.rds"))
enrichment <- readRDS(output_path("02_Statistics", "03_Enrichment", "enrichment.rds"))
rows <- contrast_rows(enrichment)
proteins <- filter(fit$protein_contrasts, universe == "full", contrast %in% COMPARISON_CONTRASTS)

protein_results <- enrichVolcano::as_da(proteins,
  contrast = "contrast", species = "Mus musculus", protein = "feature", gene = "gene",
  logfc = "logFC", t = "t", p = "P.Value", padj = "adj.P.Val", abundance = "AveExpr"
)
pathways <- enrichment$results |>
  filter(universe == "full") |>
  transmute(
    contrast,
    database = collection, pathway = term, pval = p, padj, NES, size, leadingEdge = leading_edge
  ) |>
  enrichVolcano::as_enrichment(enrichment_test = "fgsea")
ring <- \(k) {
  enrichVolcano::plot_volcano_ring(protein_results, pathways,
    contrast = k, terms = rows$term[rows$contrast == k & rows$universe == "full"],
    term_threshold = 1, labels = short_name, title = CONTRAST_NAMES[[k]],
    label_genes = with(proteins, gene[contrast == k & adj.P.Val <= ALPHA]),
    label_size = text_mm("dense"), theme = EV_THEME
  )
}

rings <- wrap_plots(map(COMPARISON_CONTRASTS, ring), ncol = 2, guides = "collect")
plot <- wrap_elements(plot = rings) +
  labs(title = "Proteins and Pathways per Contrast") +
  theme_figure()

list(plot = plot)
