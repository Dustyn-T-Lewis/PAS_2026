# Supplementary Figure 1, study, data and model, four A4 pages: design and phenotypes (A-E),
# quality control (F-I), what drives the proteome (J-M), and the pellet and the protein-level
# results (N, O). Each page carries its part of the legend (03_Figures/supplementary_legends.txt).
# Figure_1.R runs this script and puts the panels' tables in Supplementary Table 1.
source(here::here("00_Setup", "Shared_functions", "figures.R"))

panels <- run_panels("Supplementary_Figure_1")
p <- letter_titles(map(panels, "plot"))
pca <- readRDS(output_path("02_Statistics", "04_PCA", "pca.rds"))
fit <- readRDS(output_path("02_Statistics", "01_Fit", "fit.rds"))
quant <- readRDS(output_path("01_Processing", "02_Quantification", "proteins.rds"))

# D's trait headers carry units, so D takes the wider column.
design <- (p$A_design | p$B_phenotype_pca) /
  (p$C_phenotype_effects + p$D_phenotype_values + plot_layout(widths = c(0.8, 1.2))) /
  p$E_codes + plot_layout(heights = c(0.85, 1.1, 0.4))
# I is 20 points, so it takes the narrower column and H the wider.
quality <- (p$F_filtering | p$G_run_depth) /
  (p$H_normalisation + p$I_mito_share + plot_layout(widths = c(1.6, 1))) &
  theme(legend.position = "bottom")
drivers <- (p$J_proteome_pca | p$K_permanova + theme(legend.position = "bottom")) /
  (p$L_covariate_rho | p$M_component_r2) +
  plot_layout(heights = c(1.2, 1)) &
  theme(legend.position = "bottom")
results <- p$N_pellet / p$O_volcanoes + plot_layout(heights = c(0.55, 1)) &
  theme(legend.position = "bottom")

pmad <- with(filter(quant$normalization, universe == "full"), set_names(pmad, method))
legend <- page_legends(
  "Supplementary_Figure_1", c("\\(F\\)", "\\(J\\)", "\\(N\\)"),
  values = list(
    pages = 4, mice = nrow(fit$targets), per_group = max(table(fit$targets$group)),
    proteins = format(pca$proteins, big.mark = ","), alpha = ALPHA, alpha_pct = 100 * ALPHA,
    q = Q_CUTOFF, permutations = pca$permutations, chance_permutations = pca$chance_permutations,
    min_mice = MIN_MICE_DETECTED,
    pmad_none = sprintf("%.3f", pmad[["none"]]), pmad_median = sprintf("%.3f", pmad[["median"]]),
    sex_r2 = sprintf("%.2f", filter(pca$permanova, term == "sex")$r2),
    sv1_r2 = sprintf("%.2f", filter(pca$sv1_permanova, term == "sv1")$r2),
    sv1_sex_r2 = sprintf("%.2f", filter(pca$sv1_permanova, term == "sex")$r2)
  )
)
save_figure(
  list(design, quality, drivers, results), "Supplementary_Figure_1", 178, page_height(legend),
  legend
)
invisible(panels)
