# Supplementary Figure 1E: the normalised proteome of every mouse in principal components, with
# the PERMANOVA for sex and treatment printed and the direction in which the pellet's MitoCarta
# share rises (envfit), from 04_PCA. The sheet holds the mouse scores and the envfit arrow; panel
# F's sheet holds the PERMANOVA.
source(here::here("00_Setup", "Shared_functions", "figures.R"))

# PCA scores with a shaded 95% t-ellipse per group (fill: group; shape: treatment), the PERMANOVA
# terms in the top-right corner (bold at p <= 0.05), and dark grey arrows (x, y, label) from the
# origin, each named near its head, the names repelled off the points. An arrow of length 1 on an
# axis reaches 80% of the largest score.
pca_panel <- function(scores, variance, title, subtitle, permanova, arrows) {
  axis <- \(i) sprintf("PC%d (%.1f%%)", i, 100 * variance[i])
  scores <- mutate(scores, group = factor(group, FIGURE_GROUPS))
  reach <- 0.8 * max(abs(c(scores$PC1, scores$PC2)))
  arrows <- mutate(arrows, x = x * reach, y = y * reach)
  terms <- c(
    sex = "Sex", treatment = "Treatment", `sex:treatment` = CONTRAST_SHORT[["treatment_by_sex"]]
  )
  permanova <- permanova |>
    filter(term %in% names(terms)) |>
    transmute(
      text = sprintf("%s  R² %.2f, %s", terms[term], r2, format_p(p)),
      face = if_else(p <= ALPHA, "bold", "plain"),
      vjust = 1.5 + 1.35 * (row_number() - 1)
    )
  ggplot(scores, aes(PC1, PC2)) +
    stat_ellipse(
      aes(fill = group, colour = after_scale(fill)),
      geom = "polygon", type = "t", level = 0.95, linewidth = 0.3, alpha = 0.12,
      show.legend = FALSE
    ) +
    geom_segment(
      aes(0, 0, xend = x, yend = y), arrows,
      arrow = grid::arrow(length = grid::unit(1.1, "mm"), type = "closed"), linewidth = 0.45,
      colour = "grey25"
    ) +
    group_points() +
    # The points and steps along each arrow join the layer unlabelled, so the names keep clear
    # of the points and the arrows.
    ggrepel::geom_text_repel(
      aes(x, y, label = label),
      bind_rows(
        arrows, transmute(scores, x = PC1, y = PC2, label = ""),
        cross_join(select(arrows, x, y), tibble(k = 1:9 / 10)) |>
          transmute(x = x * k, y = y * k, label = "")
      ),
      size = text_mm("dense"), fontface = "bold", colour = "grey25", lineheight = 0.9,
      box.padding = unit(1, "mm"), point.size = 2, point.padding = unit(0.5, "mm"),
      min.segment.length = unit(2, "mm"), segment.size = 0.2, segment.colour = "grey50",
      max.overlaps = Inf, seed = SEED
    ) +
    geom_text(
      aes(Inf, Inf, label = text, fontface = face, vjust = vjust), permanova,
      hjust = 1.04, size = text_mm("dense"), colour = "grey15", inherit.aes = FALSE
    ) +
    scale_x_continuous(expand = expansion(mult = 0.15)) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.3))) +
    labs(x = axis(1), y = axis(2), title = title, subtitle = subtitle) +
    theme_figure()
}

inputs <- c(pca = output_path("02_Statistics", "04_PCA", "pca.rds"))
pca <- readRDS(inputs[["pca"]])
MITO_LABEL <- "MitoCarta share\n(envfit)"
proteins <- format(pca$proteins, big.mark = ",")

plot <- pca_panel(
  pca$proteome_scores, pca$proteome_variance, "Normalised Proteome",
  str_glue(
    "{proteins} proteins; {nrow(pca$proteome_scores)} mice; PERMANOVA top right"
  ),
  pca$permanova, with(pca$mito_vector, tibble(x = PC1, y = PC2, label = MITO_LABEL))
)

list(
  plot = plot,
  data = bind_rows(
    mutate(select(pca$proteome_scores, sample_id, group, PC1, PC2), what = "score"),
    mutate(pca$mito_vector, sample_id = "MitoCarta share", what = "envfit arrow")
  )
)
