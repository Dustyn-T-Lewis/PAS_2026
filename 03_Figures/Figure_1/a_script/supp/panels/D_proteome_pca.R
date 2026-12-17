# S1 Figure D: the normalised proteome of every mouse in principal components, with the direction
# in which the pellet's MitoCarta share rises (envfit), from 04_PCA. The sheet holds the mouse
# scores and the envfit arrow; panel E draws the PERMANOVA.
source(here::here("00_Setup", "Shared_functions", "figures.R"))

pca <- readRDS(output_path("02_Statistics", "04_PCA", "pca.rds"))
scores <- mutate(pca$proteome_scores, group = factor(group, FIGURE_GROUPS))
axis_title <- \(i) sprintf("PC%d (%.1f%%)", i, 100 * pca$proteome_variance[i])
# The envfit arrow has unit length; it is drawn to 80% of the largest score.
reach <- 0.8 * max(abs(c(scores$PC1, scores$PC2)))
arrow <- with(pca$mito_vector, tibble(
  x = PC1 * reach, y = PC2 * reach, label = "MitoCarta share\n(envfit)"
))

plot <- ggplot(scores, aes(PC1, PC2)) +
  stat_ellipse(
    aes(fill = group, colour = after_scale(fill)),
    geom = "polygon", type = "t", level = 0.95, linewidth = 0.3, alpha = 0.12,
    show.legend = FALSE
  ) +
  geom_segment(
    aes(0, 0, xend = x, yend = y), arrow,
    arrow = grid::arrow(length = grid::unit(1.1, "mm"), type = "closed"), linewidth = 0.45,
    colour = "grey25"
  ) +
  group_points() +
  # The points and steps along the arrow join the layer unlabelled, so the name keeps clear
  # of the points and the arrow.
  ggrepel::geom_text_repel(
    aes(x, y, label = label),
    bind_rows(
      arrow, transmute(scores, x = PC1, y = PC2, label = ""),
      cross_join(select(arrow, x, y), tibble(k = 1:9 / 10)) |>
        transmute(x = x * k, y = y * k, label = "")
    ),
    size = text_mm("dense"), fontface = "bold", colour = "grey25", lineheight = 0.9,
    box.padding = unit(1, "mm"), point.size = 2, point.padding = unit(0.5, "mm"),
    min.segment.length = unit(2, "mm"), segment.size = 0.2, segment.colour = "grey50",
    max.overlaps = Inf, seed = SEED
  ) +
  scale_x_continuous(expand = expansion(mult = 0.15)) +
  scale_y_continuous(expand = expansion(mult = 0.1)) +
  labs(
    x = axis_title(1), y = axis_title(2), title = "Normalised Proteome",
    subtitle = str_glue("{format(pca$proteins, big.mark = \",\")} proteins; {nrow(scores)} mice")
  ) +
  theme_figure()

list(
  plot = plot,
  data = bind_rows(
    mutate(select(pca$proteome_scores, sample_id, group, PC1, PC2), what = "score"),
    mutate(pca$mito_vector, sample_id = "MitoCarta share", what = "envfit arrow")
  )
)
