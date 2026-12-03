# Supplementary Figure 2, supporting Figure 1, four A4 pages: protein-level responses and the set
# calls under models A, B and C (A to C), the Figure 1 rows under each model (D), the protein calls
# under each processing variant and model (E, F), and the compartments and hypotheses named in
# advance (G, H). Each page carries its part of the legend (03_Figures/supplementary_legends.txt).
# Figure_1.R runs this script and puts the panels' tables in Supplementary Table 1.
source(here::here("00_Setup", "Shared_functions", "figures.R"))

panels <- run_panels("Supplementary_Figure_2")
p <- map(panels, "plot")
sens <- readRDS(output_path("02_Statistics", "05_Sensitivity", "sensitivity.rds"))
fit <- readRDS(output_path("02_Statistics", "01_Fit", "fit.rds"))

# A and B have fixed sizes; B is wrapped whole, so A's row alignment cannot stretch it, and C fills
# the column under it.
beside_a <- wrap_elements(full = p$B_female_vs_male) / p$C_model_counts +
  plot_layout(heights = c(1.15, 1))
proteins <- p$A_top_proteins | beside_a
variants <- p$E_variant_counts / p$F_variant_proteins + plot_layout(heights = c(0.55, 1))
# One key for both grids (same NES, FDR and database scales).
hypotheses <- (p$G_compartments | p$H_literature) + plot_layout(guides = "collect") &
  theme(legend.position = "bottom")

legend <- figure_legend("Supplementary_Figure_2", values = list(
  pages = 4, alpha = ALPHA, fdr_loose = sprintf("%.2f", FDR_LOOSE),
  per_group = max(table(fit$targets$group)),
  proteins = format(max(sens$counts$tests), big.mark = ","), top_n = sens$top_n,
  compartment_min = side_list_size(0)$compartments[1],
  top_proteins = panels$A_top_proteins$rows_per_block,
  min_detected = panels$A_top_proteins$min_detected
))
save_supplement(list(proteins, p$D_model_rows, variants, hypotheses),
  page_legends(legend, c("D", "E", "G")), "Supplementary_Figure_2",
  figure_mm = c(panels$A_top_proteins$height_mm, panels$D_model_rows$height_mm, NA, NA)
)
invisible(panels)
