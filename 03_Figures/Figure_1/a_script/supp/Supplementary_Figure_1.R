# Supplementary Figure 1, supporting Figure 1, on A4 pages that each carry their part of the
# legend (03_Figures/supplementary_legends.txt): data quality (A to D), what drives the proteome
# (E to G), protein-level results (H to J), the protein calls under each processing variant and
# model (K, L), what adjusting for covariates does to the protein results (M to Q), the pathway
# calls under each model (R, S), the compartments and hypotheses named in advance (T, U), and the
# leading-edge proteins of the Figure 1A pathways in every mouse (V, a page per block).
# Figure_1.R runs this script and puts the panels' tables in Supplementary Table 1.
source(here::here("00_Setup", "Shared_functions", "figures.R"))

panels <- run_panels("Supplementary_Figure_1")
heatmap <- panels$V_leading_edge
p <- letter_titles(map(discard_at(panels, "V_leading_edge"), "plot"))
pca <- readRDS(output_path("02_Statistics", "04_PCA", "pca.rds"))
fit <- readRDS(output_path("02_Statistics", "01_Fit", "fit.rds"))
quant <- readRDS(output_path("01_Processing", "02_Quantification", "proteins.rds"))
sens <- readRDS(output_path("02_Statistics", "05_Sensitivity", "sensitivity.rds"))

bottom_keys <- theme(legend.position = "bottom")
# D is 20 points, so it takes the narrower column and C the wider.
quality <- (p$A_filtering | p$B_run_depth) /
  (p$C_normalisation + p$D_mito_share + plot_layout(widths = c(1.6, 1))) & bottom_keys
drivers <- (p$E_proteome_pca | p$F_permanova) / p$G_pellet +
  plot_layout(heights = c(1, 0.75)) & bottom_keys
# J is square and wrapped whole, so I's row alignment cannot stretch it.
proteins <- p$H_volcanoes / (p$I_top_proteins | wrap_elements(full = p$J_female_vs_male)) +
  plot_layout(heights = c(0.8, 1)) & theme(legend.position = "bottom", legend.box = "vertical")
variants <- p$K_variant_counts / p$L_variant_proteins + plot_layout(heights = c(0.55, 1)) &
  bottom_keys
# N carries the models' colours for the page.
covariates <- p$M_covariate_models / (p$N_covariate_counts | p$O_covariate_se) /
  p$P_covariate_fc / p$Q_covariate_p +
  plot_layout(heights = c(0.45, 0.7, 2.2, 0.45), guides = "collect") & bottom_keys
models <- p$R_model_counts / p$S_model_rows + plot_layout(heights = c(0.22, 1)) & bottom_keys
# One above the other, each row as tall as the other's, with one key for both grids.
rows_of <- \(plot) nrow(distinct(plot$data, row))
hypotheses <- (p$T_compartments / p$U_literature) +
  plot_layout(
    guides = "collect", heights = c(rows_of(p$T_compartments), rows_of(p$U_literature))
  ) & bottom_keys
themed <- list(quality, drivers, proteins, variants, covariates, models, hypotheses)

blocks <- 4
pmad <- with(filter(quant$normalization, universe == "full"), set_names(pmad, method))
legend <- page_legends(
  "Supplementary_Figure_1", sprintf("\\(%s\\)", c("E", "H", "K", "M", "R", "T", "V")),
  part = c(seq_along(themed), rep(length(themed) + 1, blocks)),
  values = list(
    pages = length(themed) + blocks, mice = nrow(fit$targets),
    per_group = max(table(fit$targets$group)), proteins = format(pca$proteins, big.mark = ","),
    alpha = ALPHA, alpha_pct = 100 * ALPHA, fdr_loose = sprintf("%.2f", FDR_LOOSE), q = Q_CUTOFF,
    permutations = pca$permutations, min_mice = MIN_MICE_DETECTED,
    pmad_none = sprintf("%.3f", pmad[["none"]]), pmad_median = sprintf("%.3f", pmad[["median"]]),
    sex_r2 = sprintf("%.2f", filter(pca$permanova, term == "sex")$r2),
    sv1_r2 = sprintf("%.2f", filter(pca$sv1_permanova, term == "sv1")$r2),
    sv1_sex_r2 = sprintf("%.2f", filter(pca$sv1_permanova, term == "sex")$r2),
    top_n = sens$top_n, compartment_min = side_list_size(0)$compartments[1],
    top_proteins = panels$I_top_proteins$rows_per_block,
    min_detected = panels$I_top_proteins$min_detected,
    pathways = heatmap$pathways, rows = heatmap$rows, clip = heatmap$clip
  )
)
height <- page_height(legend)
stopifnot(length(heatmap$pages(height)) == blocks)
save_figure(c(themed, heatmap$pages(height)), "Supplementary_Figure_1", 178, height, legend)
invisible(panels)
