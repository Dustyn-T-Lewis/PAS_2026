# Supplementary Figure 2, supporting Figure 1, four A4 pages: protein-level responses and the set
# calls under models A, B and C (A to C), the Figure 1 rows under each model (D), the protein calls
# under each processing variant and model (E, F), and the compartments and hypotheses named in
# advance (G, H). Each page carries its part of the legend (03_Figures/supplementary_legends.txt).
# Figure_1.R runs this script and puts the panels' tables in Supplementary Table 1.
source(here::here("00_Setup", "Shared_functions", "figures.R"))

panels <- run_panels("Supplementary_Figure_2")
p <- letter_titles(map(panels, "plot"))
sens <- readRDS(output_path("02_Statistics", "05_Sensitivity", "sensitivity.rds"))
fit <- readRDS(output_path("02_Statistics", "01_Fit", "fit.rds"))

# B is square and wrapped whole, so A's row alignment cannot stretch it; C fills the column
# under it.
beside_a <- wrap_elements(full = p$B_female_vs_male) / p$C_model_counts +
  plot_layout(heights = c(1.15, 1))
proteins <- (p$A_top_proteins | beside_a) &
  theme(legend.position = "bottom", legend.box = "vertical")
variants <- p$E_variant_counts / p$F_variant_proteins + plot_layout(heights = c(0.55, 1)) &
  theme(legend.position = "bottom")
# One above the other, each row as tall as the other's, with one key for both grids (same
# NES and FDR scales).
rows_of <- \(plot) nrow(distinct(plot$data, row))
hypotheses <- (p$G_compartments / p$H_literature) +
  plot_layout(
    guides = "collect", heights = c(rows_of(p$G_compartments), rows_of(p$H_literature))
  ) &
  theme(legend.position = "bottom")

legend <- page_legends(
  "Supplementary_Figure_2", c("\\(D\\)", "\\(E\\)", "\\(G\\)"),
  values = list(
    pages = 4, alpha = ALPHA, fdr_loose = sprintf("%.2f", FDR_LOOSE),
    per_group = max(table(fit$targets$group)),
    proteins = format(max(sens$counts$tests), big.mark = ","), top_n = sens$top_n,
    compartment_min = side_list_size(0)$compartments[1],
    top_proteins = panels$A_top_proteins$rows_per_block,
    min_detected = panels$A_top_proteins$min_detected
  )
)
save_figure(
  list(proteins, p$D_model_rows, variants, hypotheses), "Supplementary_Figure_2", 178,
  page_height(legend), legend
)
invisible(panels)
