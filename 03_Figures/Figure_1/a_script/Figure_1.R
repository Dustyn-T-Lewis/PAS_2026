# Figure 1, the pathways PAS shifts (A) and the pathways that track each trait (B): two dot grids
# with their row names on the left, count bars under each on one scale, and the keys stacked in
# the space left of the bars, under the names; its legend (03_Figures/figure_legends.txt). Then
# S1 Figure, and S1 Table with the panels' tables and the full
# results behind them: every protein in the three comparison contrasts, every contrast fgsea,
# every trait fgsea and the protein-trait associations at FDR <= FDR_LOOSE.
source(here::here("03_Figures", "Figure_1", "a_script", "pathway_rows.R"))
source(here::here("00_Setup", "Shared_functions", "tables.R"))

panels <- run_panels("Figure_1")
precursors <- readRDS(output_path("01_Processing", "01_Filtering", "precursors_filtered.rds"))$y
proteins <- readRDS(output_path("01_Processing", "02_Quantification", "proteins.rds"))$proteins
mouse_order <- arrange(proteins$targets, factor(group, FIGURE_GROUPS), sample_id)$sample_id
fit <- readRDS(output_path("02_Statistics", "01_Fit", "fit.rds"))
enrichment <- readRDS(output_path("02_Statistics", "03_Enrichment", "enrichment.rds"))
panel_a <- panels$A_pathways$plot
panel_b <- panels$B_trait_pathways$plot
grids <- letter_titles(list(a = panel_a$grid, b = panel_b$grid))
no_key <- theme(legend.position = "none")
# Each bar panel's axis title stays beside its own axis.
bars <- \(panel) free(panel$bars + no_key, type = "label", side = "l")
# A plot's keys alone, to be placed by hand.
keys_of <- \(plot) {
  key <- cowplot::get_plot_component(plot + theme(legend.position = "right"), "guide-box-right")
  wrap_elements(full = key)
}
upright <- theme(
  legend.direction = "vertical", legend.title.position = "top", legend.box = "horizontal"
)
keys_a <- keys_of(panel_a$grid + upright + guides(
  shape = "none", size = guide_legend(ncol = 1, override.aes = list(fill = "grey65")),
  fill = guide_colourbar(title = "NES", barheight = unit(14, "mm"))
))
keys_b <- keys_of(panel_b$bars + upright + guides(fill = guide_legend(ncol = 2)))
columns <- \(grid) nrow(distinct(grid$data, column))
grid_and_bars <- wrap_plots(
  G = grids$a + no_key, H = grids$b + no_key, A = bars(panel_a), B = bars(panel_b),
  design = "GH\nAB", widths = c(columns(panel_a$grid), columns(panel_b$grid)),
  heights = c(max(panels$A_pathways$rows, panels$B_trait_pathways$rows) * 4.8, 28)
)
# The keys go under each grid's row names, left of its bars, as fractions of the whole figure.
figure <- wrap_elements(full = grid_and_bars) +
  inset_element(keys_a, left = 0.03, bottom = 0.035, right = 0.22, top = 0.2) +
  inset_element(keys_b, left = 0.42, bottom = 0.035, right = 0.585, top = 0.2)
save_figure(figure, "Figure_1", 200, 215)
figure_legend("Figure_1", values = list(
  alpha = ALPHA,
  rows_each_way = panels$B_trait_pathways$rows_each_way
))
write_figure_table(c(list(Figure_1 = panels), run_supplement("Figure_1")),
  full = list(
    precursors = tibble(
      precursor = rownames(precursors), protein = precursors$genes$Protein.Group,
      gene = precursors$genes$Genes, as_tibble(precursors$E[, mouse_order])
    ) |>
      arrange(gene == "", gene, protein, precursor),
    proteins = tibble(
      protein = rownames(proteins), gene = proteins$genes$Genes,
      is_mito = proteins$genes$is_mito, as_tibble(proteins$E[, mouse_order])
    ) |>
      arrange(gene == "", gene, protein),
    protein_contrasts = filter(fit$protein_contrasts, contrast %in% COMPARISON_CONTRASTS),
    contrast_fgsea = enrichment$results, association_fgsea = enrichment$association_fgsea,
    protein_associations = fit$protein_associations |>
      filter(adj.P.Val <= FDR_LOOSE) |>
      select(
        universe, phenotype, sex, feature, gene, estimate, ci_low, ci_high, t, df, P.Value,
        adj.P.Val, r, r_veh, r_pas
      )
  ),
  holds = c(
    precursors = paste(
      "Every filtered DIA-NN precursor in every mouse, log2 normalised quantity, blank where not",
      "detected (01_Filtering)."
    ),
    proteins = "Every protein's limpa log2 abundance in every mouse, the values the model reads.",
    protein_contrasts = paste(
      "Every protein in the three comparison contrasts, full proteome and MitoCarta (01_Fit)."
    ),
    contrast_fgsea = paste(
      "Every fgsea set in every contrast, full proteome and MitoCarta (03_Enrichment)."
    ),
    association_fgsea = paste(
      "Every fgsea set at every trait within each sex, full proteome and MitoCarta (03_Enrichment)."
    ),
    protein_associations = sprintf(
      paste(
        "Protein associations with each trait within each sex at FDR ≤ %.2f (01_Fit; the protein",
        "regressed on the z-scored trait with the group means and sv1 fitted)."
      ),
      FDR_LOOSE
    )
  )
)
