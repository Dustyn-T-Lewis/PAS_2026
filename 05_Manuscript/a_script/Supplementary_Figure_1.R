# Supplementary Figure 1, study, data and model, four A4 pages: design and phenotypes (A-E),
# quality control (F-I), what drives the proteome (J-N) and the protein-level results (O-Q). Each
# page carries its part of the legend (05_Manuscript/supplementary_legends.txt); one workbook.
source(here::here("00_Setup", "Shared_functions", "helpers.R"))

panels <- run_panels("Supplementary_Figure_1", c(
  "a_design", "b_phenotype_pca", "c_phenotype_effects", "d_phenotype_values", "e_codes",
  "f_filtering", "g_run_depth", "h_normalisation", "i_mito_share",
  "j_pca_before", "k_pca_after", "l_permanova", "m_covariate_rho", "n_pellet",
  "o_component_r2", "p_protein_counts", "q_volcanoes"
))
p <- map(panels, "plot")
pca <- readRDS(output_path("02_Statistics", "04_PCA", "pca.rds"))
fit <- readRDS(output_path("02_Statistics", "01_Fit", "fit.rds"))

design <- (p$a_design | p$b_phenotype_pca) / (p$c_phenotype_effects | p$d_phenotype_values) /
  p$e_codes + plot_layout(heights = c(0.85, 1.1, 0.4))
# I is 20 points, so it takes the narrower column and H the wider.
quality <- (p$f_filtering | p$g_run_depth) /
  (p$h_normalisation + p$i_mito_share + plot_layout(widths = c(1.6, 1)))
pcas <- (p$j_pca_before | p$k_pca_after) + plot_layout(guides = "collect") &
  theme(legend.position = "bottom", legend.box = "horizontal")
drivers <- wrap_elements(full = pcas) /
  (p$l_permanova + theme(legend.position = "bottom") | p$m_covariate_rho) / p$n_pellet +
  plot_layout(heights = c(1.35, 0.9, 0.85))
# Q's y title kept by its own axis, not aligned with O's long row names.
proteins <- (p$o_component_r2 | p$p_protein_counts) /
  free(p$q_volcanoes, type = "label", side = "l") +
  plot_layout(heights = c(1.15, 0.85))

legends <- page_legends("Supplementary_Figure_1", c("F", "J", "O"), values = list(
  mice = nrow(fit$targets), per_group = max(table(fit$targets$group)),
  proteins = format(pca$proteins, big.mark = ","), alpha = ALPHA, alpha_pct = 100 * ALPHA,
  q = Q_CUTOFF,
  permutations = pca$permutations, chance_permutations = pca$chance_permutations,
  min_mice = MIN_MICE_DETECTED,
  sex_r2 = sprintf("%.2f", filter(pca$permanova, term == "sex")$r2),
  sv1_r2 = sprintf("%.2f", filter(pca$sv1_permanova, term == "sv1")$r2),
  sv1_sex_r2 = sprintf("%.2f", filter(pca$sv1_permanova, term == "sex")$r2)
))
save_supplement(list(design, quality, drivers, proteins), legends, "Supplementary_Figure_1")
write_figure_workbook(panels, "Supplementary_Figure_1")
