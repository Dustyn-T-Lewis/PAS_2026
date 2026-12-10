# Figure 1, the pathways PAS shifts (A) and the pathways that track each trait (B): two dot grids
# with their row names on the left, count bars under each on one scale, and the keys stacked in
# the space left of the bars, under the names; its legend (03_Figures/figure_legends.txt). Then
# Supplementary Figures 1 to 5, and Supplementary Table 1 with their panels' tables and the full
# results behind them: every protein in the three comparison contrasts, every contrast fgsea,
# every trait fgsea, the protein-trait associations at FDR <= FDR_LOOSE and every leading-edge
# protein of every Figure 1 row.
source(here::here("00_Setup", "Shared_functions", "figures.R"))
source(here::here("00_Setup", "Shared_functions", "tables.R"))

panels <- run_panels("Figure_1")
fit <- readRDS(output_path("02_Statistics", "01_Fit", "fit.rds"))
enr <- readRDS(output_path("02_Statistics", "03_Enrichment", "enrichment.rds"))
a <- panels$A_pathways$plot
b <- panels$B_trait_pathways$plot
grids <- letter_titles(list(a = a$grid, b = b$grid))
no_key <- theme(legend.position = "none")
# The bars' axis titles keep to their axes, not to the grids' row names above them.
bars <- \(panel) free(panel$bars + no_key, type = "label", side = "l")
upright <- theme(
  legend.direction = "vertical", legend.title.position = "top", legend.box = "horizontal"
)
keys_a <- keys_of(a$grid + upright + guides(
  shape = "none", size = guide_legend(ncol = 1, override.aes = list(fill = "grey65")),
  fill = guide_colourbar(title = "NES", barheight = unit(14, "mm"))
))
keys_b <- keys_of(b$bars + upright + guides(fill = guide_legend(ncol = 2)))
columns <- \(grid) nrow(distinct(grid$data, column))
grid_and_bars <- wrap_plots(
  G = grids$a + no_key, H = grids$b + no_key, A = bars(a), B = bars(b),
  design = "GH\nAB", widths = c(columns(a$grid), columns(b$grid)),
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
supplements <- run_supplements("Figure_1")
write_figure_table(c(list(Figure_1 = panels), supplements),
  full = list(
    leading_edges = supplements$Supplementary_Figure_5$A_leading_edge$leading_edges,
    protein_contrasts = filter(fit$protein_contrasts, contrast %in% COMPARISON_CONTRASTS),
    contrast_fgsea = enr$results, association_fgsea = enr$association_fgsea,
    protein_associations = fit$protein_associations |>
      filter(adj.P.Val <= FDR_LOOSE) |>
      select(
        universe, phenotype, sex, feature, gene, estimate, ci_low, ci_high, t, df, P.Value,
        adj.P.Val, r, r_veh, r_pas
      )
  ),
  holds = c(
    leading_edges = paste(
      "Every leading-edge protein of every Figure 1 row (panels A and B), at the contrast or trait",
      "that chose the row (effect: log2 FC or slope there), with its fibre r; Supplementary",
      "Figures 4 and 5 draw them."
    ),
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
