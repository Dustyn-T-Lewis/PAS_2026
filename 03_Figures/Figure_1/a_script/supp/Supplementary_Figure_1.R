# S1 Figure, supporting Figure 1, on A4 pages that each carry their part of the legend
# (03_Figures/supplementary_legends.txt): data quality (A to C), what drives the proteome (D to F),
# protein and pathway results (G on its own page, H to J), the protein calls under each processing
# variant (K, L), the models of the protein fit and the pathway calls under them (M to O), the
# compartments and hypotheses named in advance (P, Q), and the leading-edge proteins of the
# Figure 1A pathways in every mouse (R, a page per block). Figure_1.R runs this script and puts the
# panels' tables in S1 Table.
source(here::here("00_Setup", "Shared_functions", "figures.R"))

panels <- run_panels("Supplementary_Figure_1")
heatmap <- panels$R_leading_edge
plots <- letter_titles(map(discard_at(panels, "R_leading_edge"), "plot"))
pca <- readRDS(output_path("02_Statistics", "04_PCA", "pca.rds"))
targets <- readRDS(
  output_path("01_Processing", "02_Quantification", "proteins.rds")
)$proteins$targets
sensitivity <- readRDS(output_path("02_Statistics", "05_Sensitivity", "sensitivity.rds"))

# One above the other, each row as tall as the other's, with one key for both grids.
rows_of <- \(plot) nrow(distinct(plot$data, row))
pages <- list(
  (plots$A_filtering | plots$B_run_depth) / plots$C_mito_share,
  (plots$D_proteome_pca | plots$E_permanova) / plots$F_pellet + plot_layout(heights = c(1, 0.75)),
  plots$G_volcano_rings,
  plots$H_top_proteins | (plots$I_female_vs_male / plots$J_nes_scatter) +
    plot_layout(widths = c(1, 1.1)),
  plots$K_variant_counts / plots$L_variant_proteins + plot_layout(heights = c(0.55, 1)),
  plots$M_models / plots$N_model_counts / plots$O_model_rows +
    plot_layout(heights = c(0.3, 0.3, 1)),
  plots$P_compartments / plots$Q_literature + plot_layout(
    guides = "collect", heights = c(rows_of(plots$P_compartments), rows_of(plots$Q_literature))
  )
) |>
  map(\(page) page & theme(legend.position = "bottom", legend.box = "vertical"))

blocks <- 4
legend <- page_legends(
  "Supplementary_Figure_1", sprintf("\\(%s\\)", c("D", "G", "H", "K", "M", "P", "R")),
  part = c(seq_along(pages), rep(length(pages) + 1, blocks)),
  values = list(
    pages = length(pages) + blocks, mice = nrow(targets),
    per_group = max(table(targets$group)), proteins = format(pca$proteins, big.mark = ","),
    alpha = ALPHA, alpha_pct = 100 * ALPHA, fdr_loose = sprintf("%.2f", FDR_LOOSE), q = Q_CUTOFF,
    permutations = pca$permutations, min_mice = MIN_MICE_DETECTED,
    sex_r2 = sprintf("%.2f", filter(pca$permanova, term == "sex")$r2),
    sv1_r2 = sprintf("%.2f", filter(pca$sv1_permanova, term == "sv1")$r2),
    sv1_sex_r2 = sprintf("%.2f", filter(pca$sv1_permanova, term == "sex")$r2),
    top_n = sensitivity$top_n, compartment_min = SIDE_LIST_MIN[["compartments"]],
    top_proteins = panels$H_top_proteins$rows_per_block,
    pathways = heatmap$pathways, rows = heatmap$rows, clip = heatmap$clip
  )
)
height <- page_height(legend)
stopifnot(length(heatmap$pages(height)) == blocks)
save_figure(c(pages, heatmap$pages(height)), "Supplementary_Figure_1", 178, height, legend)
invisible(panels)
