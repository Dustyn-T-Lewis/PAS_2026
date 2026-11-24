# Supplementary Figure 2, supporting Figure 1, four A4 pages: protein-level responses (A, B), the
# Figure 1 rows and the protein calls under models A, B and C (C, D) and under each processing
# variant (E, F), and the compartments and hypotheses named in advance (G, H). Each page carries
# its part of the legend (05_Manuscript/supplementary_legends.txt); one workbook.
source(here::here("00_Setup", "Shared_functions", "helpers.R"))

panels <- run_panels("Supplementary_Figure_2", c(
  "a_top_proteins", "b_female_vs_male", "c_model_counts", "d_model_rows",
  "e_variant_counts", "f_variant_proteins", "g_compartments", "h_literature"
))
p <- map(panels, "plot")
sens <- readRDS(output_path("02_Statistics", "05_Sensitivity", "sensitivity.rds"))
fit <- readRDS(output_path("02_Statistics", "01_Fit", "fit.rds"))

# A and B have fixed sizes; B is wrapped whole, so A's row alignment cannot stretch it, and sits
# in the top half beside A.
proteins <- p$a_top_proteins | (wrap_elements(full = p$b_female_vs_male) / plot_spacer())
# patchwork cannot apportion heights around a grid of fixed panel sizes, so D goes in whole.
models <- p$c_model_counts / wrap_elements(full = p$d_model_rows) + plot_layout(heights = c(0.4, 1))
variants <- p$e_variant_counts / p$f_variant_proteins + plot_layout(heights = c(0.55, 1))
# One key for both grids (same NES, FDR and database scales).
hypotheses <- (p$g_compartments | p$h_literature) + plot_layout(guides = "collect") &
  theme(legend.position = "bottom")

legends <- page_legends("Supplementary_Figure_2", c("C", "E", "G"), values = list(
  alpha = ALPHA, fdr_loose = sprintf("%.2f", FDR_LOOSE), per_group = max(table(fit$targets$group)),
  proteins = format(max(sens$counts$tests), big.mark = ","), top_n = sens$top_n,
  compartment_min = side_list_size(0)$compartments[1],
  top_proteins = panels$a_top_proteins$rows_per_block,
  min_detected = panels$a_top_proteins$min_detected
))
save_supplement(list(proteins, models, variants, hypotheses), legends, "Supplementary_Figure_2",
  figure_mm = c(panels$a_top_proteins$height_mm, NA, NA, NA)
)
write_figure_workbook(panels, "Supplementary_Figure_2")
