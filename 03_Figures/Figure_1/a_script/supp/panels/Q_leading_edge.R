# Supplementary Figure 1Q: every leading-edge protein of the Figure 1 panel A pathways, in every
# mouse, one page per Figure 1A block. A standard heatmap (ComplexHeatmap reference, chapters 2.7
# "Heatmap split", 3 "Heatmap annotations" and 4 "A list of heatmaps"): proteins in rows, each
# once per block under the first pathway, in Figure 1A order, whose leading edge lists it, rows
# clustered within a pathway; mice in columns, split by group. Cells, log2 abundance minus the
# protein's mean over its own sex's vehicle mice; grey, not detected in that mouse. The narrow
# heatmap at the right marks every pathway of the block that lists the protein. The composite
# calls pages(height) so each block fills its page, in two equal halves; a pathway cut by the
# break carries its name on both.
source(here::here("03_Figures", "Figure_1", "a_script", "pathway_rows.R"))
library(ComplexHeatmap)

CLIP <- 1.5
COLUMN_MM <- 1.7
TICK_MM <- 1.4
ROW_MM <- c(min = 1.3, max = 2.4)
# Above a half's rows (group titles and bar, the tick numbers), and the gap between pathways.
HALF_FRAME_MM <- 14
GAP_MM <- 1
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
sets <- contrast_rows(enr) |>
  mutate(number = row_number(), name = sprintf("%d  %s", number, label), .by = block)
pairs <- sets |>
  transmute(block, number, name, tone, universe, gene = str_split(leading_edge, ";")) |>
  unnest(gene) |>
  inner_join(protein_of, by = c("universe", "gene"))
leaf_order <- \(m) if (nrow(m) < 3) seq_len(nrow(m)) else order(hclust(dist(m))$order)
rows <- pairs |>
  summarise(
    member = list(number), number = first(number), pathway = first(name), tone = first(tone),
    pathways = paste(name, collapse = "; "),
    .by = c(block, universe, gene, feature)
  ) |>
  mutate(
    leaf = leaf_order(relative[[universe[1]]][feature, , drop = FALSE]),
    .by = c(block, number)
  ) |>
  arrange(block, number, leaf) |>
  mutate(half = 1 + (row_number() > ceiling(n() / 2)), .by = block)
values <- do.call(rbind, map2(rows$universe, rows$feature, \(u, f) relative[[u]][f, ]))
values[observed[rows$feature, mice$sample_id] == 0] <- NA

fill <- circlize::colorRamp2(
  seq(-CLIP, CLIP, length.out = 11), RColorBrewer::brewer.pal(11, "PiYG")
)
half_of <- function(at, row_mm) {
  numbers <- seq_len(max(sets$number[sets$block == rows$block[at[1]]]))
  listed <- t(sapply(rows$member[at], \(m) numbers %in% m)) * 1
  colnames(listed) <- numbers
  split <- factor(rows$pathway[at], unique(rows$pathway[at]))
  text_pt <- min(pt("dense"), row_mm * 2.7)
  Heatmap(
    values[at, ],
    col = fill, na_col = "grey86", show_heatmap_legend = FALSE,
    cluster_rows = FALSE, cluster_columns = FALSE,
    row_split = split, row_title = str_wrap(levels(split), 16), row_title_rot = 0,
    row_title_gp = le_gp("dense", fontface = "bold"),
    left_annotation = rowAnnotation(
      pathway = anno_block(gp = grid::gpar(fill = rows$tone[at[1]], col = NA)),
      width = unit(1.2, "mm")
    ),
    column_split = mice$group, column_title = GROUP_LABELS[levels(mice$group)],
    column_title_gp = le_gp("dense", fontface = "bold"), show_column_names = FALSE,
    top_annotation = HeatmapAnnotation(
      group = mice$group, col = list(group = GROUP_COLOURS), show_legend = FALSE,
      show_annotation_name = FALSE, simple_anno_size = unit(1.4, "mm")
    ),
    rect_gp = grid::gpar(col = "white", lwd = 0.25), row_gap = unit(GAP_MM, "mm"),
    column_gap = unit(0.6, "mm"),
    width = unit(COLUMN_MM * ncol(values), "mm"), height = unit(row_mm * length(at), "mm")
  ) +
    Heatmap(
      listed,
      col = c(`0` = "grey96", `1` = "grey25"), show_heatmap_legend = FALSE,
      cluster_columns = FALSE, column_names_side = "top", column_names_rot = 0,
      column_names_centered = TRUE, column_names_gp = le_gp("dense"),
      row_labels = rows$gene[at],
      row_names_gp = grid::gpar(fontsize = text_pt, fontface = "italic", fontfamily = "Helvetica"),
      rect_gp = grid::gpar(col = "white", lwd = 0.25), width = unit(TICK_MM * ncol(listed), "mm")
    )
}
keys <- packLegend(
  Legend(
    col_fun = fill, title = "log2 vs own-sex VEH", at = c(-CLIP, 0, CLIP),
    direction = "horizontal", title_position = "lefttop",
    title_gp = le_gp("label", fontface = "bold"), labels_gp = le_gp("body")
  ),
  Legend(
    labels = c("not detected in that mouse", "also in that pathway's leading edge"),
    legend_gp = grid::gpar(fill = c("grey86", "grey25")), labels_gp = le_gp("body"), nrow = 1,
    gap = unit(4, "mm")
  ),
  direction = "horizontal", column_gap = unit(8, "mm")
)
KEY_MM <- 12
TITLE_MM <- 9
# One page per block at the page's free height: a title row, the two halves from the top, the keys.
pages <- function(height) {
  body_mm <- height - TITLE_MM - KEY_MM
  map(levels(droplevels(rows$block)), \(b) {
    halves <- split(which(rows$block == b), rows$half[rows$block == b])
    frame_mm <- map_dbl(halves, \(at) HALF_FRAME_MM + GAP_MM * n_distinct(rows$number[at]))
    row_mm <- min(ROW_MM[["max"]], (body_mm - frame_mm) / lengths(halves))
    stopifnot("a block does not fit its page" = row_mm >= ROW_MM[["min"]])
    drawn <- map2(halves, frame_mm, \(at, frame) {
      wrap_elements(full = grid::grid.grabExpr(
        {
          grid::pushViewport(grid::viewport(
            y = 1, just = "top", height = unit(row_mm * length(at) + frame, "mm")
          ))
          draw(half_of(at, row_mm), newpage = FALSE, padding = unit(c(0, 0, 0, 0), "mm"))
          grid::popViewport()
        },
        width = unit(89, "mm"),
        height = unit(body_mm, "mm")
      ))
    })
    title <- ggplot() +
      labs(title = sprintf("Q   Leading-Edge Proteins, %s Pathways", b)) +
      theme_figure() +
      theme(plot.title.position = "plot", panel.border = element_blank())
    wrap_plots(
      title, wrap_plots(drawn, nrow = 1),
      wrap_elements(full = grid::grid.grabExpr(draw(keys))),
      ncol = 1, heights = unit(c(TITLE_MM, 1, KEY_MM), c("mm", "null", "mm"))
    )
  })
}

list(
  pages = pages,
  pathways = nrow(sets),
  rows = nrow(rows),
  clip = CLIP,
  data = select(rows, block, pathway, pathways, universe, gene, feature)
)
