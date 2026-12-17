# S1 Figure F: every pellet measure per mouse (02_Composition) and sv1 (03_Design),
# each scaled across the 20 mice for colour, with the three shares of signal printed in their cells.
source(here::here("00_Setup", "Shared_functions", "figures.R"))

study_design <- readRDS(output_path("01_Processing", "03_Design", "design.rds"))
composition <- readRDS(output_path("02_Statistics", "02_Composition", "composition.rds"))
SHARES <- c("mito_share", "contractile_share", "hb")
MEASURES <- c(
  str_remove(composition$measures, " \\(% of signal\\)") |> set_names(names(composition$measures)),
  sv1 = "sv1"
)
WIDTH_MM <- 135

mice <- composition$pellet |>
  left_join(select(study_design$surrogate, sample_id, sv1), by = "sample_id") |>
  arrange(factor(group, FIGURE_GROUPS), sample_id)
z_scores <- t(scale(as.matrix(mice[names(MEASURES)])))
sizes <- count(composition$members, measure)
rownames(z_scores) <- if_else(
  names(MEASURES) %in% sizes$measure,
  sprintf("%s (%d)", MEASURES, sizes$n[match(names(MEASURES), sizes$measure)]),
  MEASURES
)
kind <- factor(
  case_when(
    names(MEASURES) %in% SHARES ~ "Share of signal", names(MEASURES) == "sv1" ~ "Design",
    .default = "GO:CC score"
  ),
  c("Share of signal", "GO:CC score", "Design")
)
pellet_heatmap <- ComplexHeatmap::Heatmap(z_scores,
  name = "z", col = circlize::colorRamp2(c(-2, 0, 2), c("#C51B7D", "white", "#4D9221")),
  cluster_rows = FALSE, cluster_columns = FALSE,
  column_split = factor(mice$group, FIGURE_GROUPS), column_title = GROUP_LABELS[FIGURE_GROUPS],
  column_title_gp = heatmap_text("dense", fontface = "bold"), column_gap = unit(1.2, "mm"),
  row_split = kind, row_title_gp = heatmap_text("dense", fontface = "bold"), row_title_rot = 0,
  row_gap = unit(1.2, "mm"), row_names_gp = heatmap_text("dense"), row_names_side = "left",
  column_labels = str_sub(mice$sample_id, -1), column_names_gp = heatmap_text("dense"),
  column_names_rot = 0, column_names_centered = TRUE,
  top_annotation = group_bar(mice$group, 1.6),
  rect_gp = grid::gpar(col = "white", lwd = 0.3 * .pt),
  cell_fun = \(j, i, x, y, width, height, fill) {
    if (names(MEASURES)[i] %in% SHARES) {
      grid::grid.text(sprintf("%.1f", mice[[names(MEASURES)[i]]][j]), x, y,
        gp = heatmap_text("dense", col = if (abs(z_scores[i, j]) > 1.5) "white" else "grey10")
      )
    }
  },
  width = unit(WIDTH_MM - 45, "mm"), height = unit(length(MEASURES) * 4.2, "mm"),
  heatmap_legend_param = list(
    title = "z across mice", title_gp = heatmap_text("label", fontface = "bold", col = "grey20"),
    labels_gp = heatmap_text("body"),
    direction = "horizontal", legend_width = unit(18, "mm"), grid_height = unit(2, "mm"),
    title_position = "topcenter", at = c(-2, 0, 2)
  )
)
grob <- grid::grid.grabExpr(
  ComplexHeatmap::draw(
    pellet_heatmap,
    heatmap_legend_side = "bottom", padding = unit(rep(1, 4), "mm")
  ),
  width = unit(WIDTH_MM + 25, "mm"), height = unit(length(MEASURES) * 4.2 + 26, "mm")
)
plot <- wrap_elements(plot = grob) +
  labs(
    title = "Pellet Composition per Mouse",
    subtitle = paste(
      "Each measure scaled across the", nrow(mice), "mice; printed: the shares",
      "(%, haemoglobin as centred log2).<br>GO:CC score: mean scaled log2 abundance of the",
      "set's proteins (n detected in ≥",
      paste0(MIN_MICE_DETECTED, " mice)")
    )
  ) +
  theme_figure()

list(plot = plot, data = select(mice, sample_id, group, all_of(names(MEASURES))))
