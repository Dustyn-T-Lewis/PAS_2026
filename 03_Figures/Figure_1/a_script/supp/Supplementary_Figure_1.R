# Supplementary Figure 1, study, data and model, four A4 pages: design and phenotypes (A-E),
# quality control (F-I), what drives the proteome (J-N) and the protein-level results (O-Q). Each
# page carries its part of the legend (03_Figures/supplementary_legends.txt); its panels' tables
# go to Supplementary Table 1.
source(here::here("00_Setup", "Shared_functions", "helpers.R"))

panels <- run_panels("Supplementary_Figure_1")
p <- map(panels, "plot")
pca <- readRDS(output_path("02_Statistics", "04_PCA", "pca.rds"))
fit <- readRDS(output_path("02_Statistics", "01_Fit", "fit.rds"))

design <- (p$A_design | p$B_phenotype_pca) / (p$C_phenotype_effects | p$D_phenotype_values) /
  p$E_codes + plot_layout(heights = c(0.85, 1.1, 0.4))
# I is 20 points, so it takes the narrower column and H the wider.
quality <- (p$F_filtering | p$G_run_depth) /
  (p$H_normalisation + p$I_mito_share + plot_layout(widths = c(1.6, 1)))
pcas <- (p$J_pca_before | p$K_pca_after) + plot_layout(guides = "collect") &
  theme(legend.position = "bottom", legend.box = "horizontal")
drivers <- wrap_elements(full = pcas) /
  (p$L_permanova + theme(legend.position = "bottom") | p$M_covariate_rho) / p$N_pellet +
  plot_layout(heights = c(1.35, 0.9, 0.85))
# Q's y title kept by its own axis, not aligned with O's long row names.
proteins <- (p$O_component_r2 | p$P_protein_counts) /
  free(p$Q_volcanoes, type = "label", side = "l") +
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
write_figure_table(panels, "Supplementary_Figure_1")
