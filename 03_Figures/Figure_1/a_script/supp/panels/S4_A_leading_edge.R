# Supplementary Figure 4: every leading-edge protein of every Figure 1 panel A row, in every
# mouse. A standard heatmap (ComplexHeatmap reference, chapters 2.7 "Heatmap split" and 3
# "Heatmap annotations"): proteins in rows, split by pathway and ordered within it by
# hierarchical clustering; mice in columns, split by group. Cells, log2 abundance minus the
# protein's mean over its own sex's vehicle mice; grey, not detected in that mouse. A page
# holds whole pathways, up to ROWS_PER_PAGE proteins.
source(here::here("00_Setup", "Shared_functions", "figures.R"))
library(ComplexHeatmap)

ROWS_PER_PAGE <- 90
ROW_MM <- 2.1
COLUMN_MM <- 4.2
CLIP <- 1.5
enr <- readRDS(output_path("02_Statistics", "03_Enrichment", "enrichment.rds"))
fit <- readRDS(output_path("02_Statistics", "01_Fit", "fit.rds"))
observed <- readRDS(
  output_path("01_Processing", "02_Quantification", "proteins.rds")
)$proteins$other$n.observations

mice <- as_tibble(fit$targets) |>
  mutate(group = factor(group, FIGURE_GROUPS)) |>
  arrange(group, sample_id)
relative <- map(fit$E_norm, \(E) {
  E <- E[, mice$sample_id]
  E - sapply(mice$sex, \(s) rowMeans(E[, mice$sex == s & mice$treatment == "VEH"]))
})
protein_of <- fit$protein_contrasts |>
  filter(contrast == SEX_CONTRASTS[["female"]]) |>
  filter(one_per_gene(feature, gene, AveExpr), .by = universe) |>
  select(universe, gene, feature)
rows <- contrast_rows(enr) |>
  transmute(
    block, term, universe,
    gene = str_split(leading_edge, ";"),
    title = sprintf(
      "%s\n%s, NES %s, FDR %s", str_wrap(label, 30), block, minus_sign(sprintf("%.2f", NES)),
      signif(padj, 1)
    )
  ) |>
  unnest(gene) |>
  inner_join(protein_of, by = c("universe", "gene")) |>
  mutate(
    leaf = order(hclust(dist(relative[[universe[1]]][feature, ]))$order),
    title = factor(title, unique(title)), .by = term
  ) |>
  arrange(title, leaf)
# A pathway stays on one page; a new page starts when the next pathway would pass ROWS_PER_PAGE.
sizes <- count(rows, title)$n
filled <- accumulate(sizes, \(on_page, n) if (on_page + n > ROWS_PER_PAGE) n else on_page + n)
rows$page <- rep(cumsum(filled == sizes), sizes)
values <- do.call(rbind, map2(rows$universe, rows$feature, \(u, f) relative[[u]][f, ]))
values[observed[rows$feature, mice$sample_id] == 0] <- NA

fill <- circlize::colorRamp2(
  seq(-CLIP, CLIP, length.out = 11), RColorBrewer::brewer.pal(11, "PiYG")
)
heatmap_of <- function(at) {
  Heatmap(
    values[at, ],
    name = "log2 vs own-sex VEH", col = fill, na_col = "grey86",
    cluster_rows = FALSE, cluster_columns = FALSE,
    row_split = droplevels(rows$title[at]), row_title_rot = 0,
    row_title_gp = le_gp("dense", fontface = "bold"),
    row_labels = rows$gene[at], row_names_gp = le_gp("dense", fontface = "italic"),
    column_split = mice$group, column_title = GROUP_LABELS[levels(mice$group)],
    column_title_gp = le_gp("body", fontface = "bold"), show_column_names = FALSE,
    top_annotation = HeatmapAnnotation(
      group = mice$group, col = list(group = GROUP_COLOURS), show_legend = FALSE,
      show_annotation_name = FALSE, simple_anno_size = unit(1.6, "mm")
    ),
    rect_gp = grid::gpar(col = "white", lwd = 0.4), row_gap = unit(1.2, "mm"),
    column_gap = unit(0.8, "mm"),
    width = unit(COLUMN_MM * ncol(values), "mm"), height = unit(ROW_MM * length(at), "mm"),
    heatmap_legend_param = list(
      direction = "horizontal", at = c(-CLIP, 0, CLIP), title_position = "lefttop",
      title_gp = le_gp("label", fontface = "bold"), labels_gp = le_gp("body")
    )
  )
}
not_detected <- Legend(
  labels = "not detected in that mouse", legend_gp = grid::gpar(fill = "grey86"),
  labels_gp = le_gp("body")
)
pages <- split(seq_len(nrow(rows)), rows$page)
page_mm <- \(at) ROW_MM * length(at) + 1.2 * n_distinct(rows$title[at]) + 26
plots <- map(pages, \(at) {
  wrap_elements(full = grid::grid.grabExpr(
    draw(heatmap_of(at),
      heatmap_legend_side = "bottom", annotation_legend_side = "bottom",
      annotation_legend_list = list(not_detected), merge_legend = TRUE
    ),
    width = unit(178, "mm"), height = unit(page_mm(at), "mm")
  )) +
    plot_spacer() + plot_layout(ncol = 1, heights = unit(c(page_mm(at), 1), c("mm", "null")))
})

list(
  plot = unname(plots),
  height_mm = max(map_dbl(pages, page_mm)) + 6,
  pathways = n_distinct(rows$term),
  proteins = nrow(rows),
  clip = CLIP,
  data = select(rows, block, set = term, universe, gene, feature, page)
)
