# Supplementary Figure 1 N: every pellet measure per mouse (02_Composition) and sv1 (03_Design),
# each scaled across the 20 mice for colour, with the three shares of signal printed in their cells.
source(here::here("00_Setup", "Shared_functions", "figures.R"))

inputs <- c(
  composition = output_path("02_Statistics", "02_Composition", "composition.rds"),
  design = output_path("01_Processing", "03_Design", "design.rds")
)
comp <- readRDS(inputs[["composition"]])
SHARES <- c("mito_share", "contractile_share", "hb")
MEASURES <- c(
  str_remove(comp$measures, " \\(% of signal\\)") |> set_names(names(comp$measures)),
  sv1 = "sv1"
)
WIDTH_MM <- 135

mice <- comp$pellet |>
  left_join(select(readRDS(inputs[["design"]])$surrogate, sample_id, sv1), by = "sample_id") |>
  arrange(factor(group, FIGURE_GROUPS), sample_id)
z <- t(scale(as.matrix(mice[names(MEASURES)])))
sizes <- count(comp$members, measure)
rownames(z) <- if_else(
  names(MEASURES) %in% sizes$measure,
  sprintf("%s (%d)", MEASURES, sizes$n[match(names(MEASURES), sizes$measure)]),
  MEASURES
)
kind <- factor(
  case_when(
    names(MEASURES) %in% SHARES ~ "% of signal", names(MEASURES) == "sv1" ~ "Design",
    .default = "GO:CC score"
  ),
  c("% of signal", "GO:CC score", "Design")
)
heatmap <- ComplexHeatmap::Heatmap(z,
  name = "z", col = circlize::colorRamp2(c(-2, 0, 2), c("#C51B7D", "white", "#4D9221")),
  cluster_rows = FALSE, cluster_columns = FALSE,
  column_split = factor(mice$group, FIGURE_GROUPS), column_title = GROUP_LABELS[FIGURE_GROUPS],
  column_title_gp = le_gp("dense", fontface = "bold"), column_gap = unit(1.2, "mm"),
  row_split = kind, row_title_gp = le_gp("dense", fontface = "bold"), row_title_rot = 0,
  row_gap = unit(1.2, "mm"), row_names_gp = le_gp("dense"), row_names_side = "left",
  column_labels = str_sub(mice$sample_id, -1), column_names_gp = le_gp("dense"),
  column_names_rot = 0, column_names_centered = TRUE,
  top_annotation = ComplexHeatmap::HeatmapAnnotation(
    group = mice$group, col = list(group = GROUP_COLOURS), show_legend = FALSE,
    show_annotation_name = FALSE, simple_anno_size = unit(1.6, "mm")
  ),
  rect_gp = grid::gpar(col = "white", lwd = 0.3 * .pt),
  cell_fun = \(j, i, x, y, width, height, fill) {
    if (names(MEASURES)[i] %in% SHARES) {
      grid::grid.text(sprintf("%.1f", mice[[names(MEASURES)[i]]][j]), x, y,
        gp = le_gp("dense", col = if (abs(z[i, j]) > 1.5) "white" else "grey10")
      )
    }
  },
  width = unit(WIDTH_MM - 35, "mm"), height = unit(length(MEASURES) * 4.2, "mm"),
  heatmap_legend_param = list(
    title = "Scaled across mice (z)", title_gp = le_gp("label", fontface = "bold", col = "grey20"),
    labels_gp = le_gp("body"),
    direction = "horizontal", legend_width = unit(18, "mm"), grid_height = unit(2, "mm"),
    title_position = "topcenter", at = c(-2, 0, 2)
  )
)
grob <- grid::grid.grabExpr(
  ComplexHeatmap::draw(heatmap, heatmap_legend_side = "right", padding = unit(rep(1, 4), "mm")),
  width = unit(WIDTH_MM + 30, "mm"), height = unit(length(MEASURES) * 4.2 + 16, "mm")
)
# Drawn into an empty plot, so its letter and title sit as every other panel's do.
plot <- ggplot() +
  annotation_custom(grob) +
  labs(
    title = "Pellet Composition per Mouse",
    subtitle = paste(
      "Each measure scaled across the", nrow(mice), "mice; printed: share of signal (%).<br>GO:CC",
      "score: mean scaled log2 abundance of the set's proteins (n detected in ≥",
      paste0(MIN_MICE_DETECTED, " mice)")
    )
  ) +
  theme_figure() +
  theme(
    axis.text = element_blank(), axis.title = element_blank(), panel.grid = element_blank(),
    panel.border = element_blank(),
    axis.ticks = element_blank()
  )

list(plot = plot, data = select(mice, sample_id, group, all_of(names(MEASURES))))
