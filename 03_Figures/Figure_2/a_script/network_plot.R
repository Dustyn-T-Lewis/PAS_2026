# The network drawing Figure 2 panels B and C share. Sources figures.R, so a panel sources this
# file alone.
source(here::here("00_Setup", "Shared_functions", "figures.R"))

# One sex's network in one space (ggraph's stress layout, which packs the linked groups side by
# side): node fill log2 FC, area -log10 of the Pi score, ring and bold name at FDR <= FDR_LOOSE; a
# rounded box around each linked group, coloured by its GO cellular component, with a key of the
# components under the panel; keys = FALSE leaves the fill and size keys to the other panel. The
# subtitle gives the links among the lower proteins against chance.
PI_CAP <- 6
network_panel <- function(sex, title, keys = TRUE) {
  networks <- readRDS(output_path("02_Statistics", "06_Networks", "networks.rds"))
  nodes <- filter(networks$nodes, .data$sex == .env$sex) |>
    mutate(
      size = pmin(-log10(pi_score), PI_CAP), strong = adj.P.Val <= FDR_LOOSE,
      component = short_name(title)
    )
  net <- igraph::graph_from_data_frame(
    filter(networks$edges, .data$sex == .env$sex)[c("from", "to")],
    directed = FALSE, vertices = relocate(nodes, gene)
  )
  set.seed(SEED)
  layout <- ggraph::create_layout(net, "stress", bbox = 8)
  density <- filter(networks$density, contrast == SEX_CONTRASTS[[sex]], proteins_tested == "lower")
  plot <- ggraph::ggraph(layout) +
    ggforce::geom_mark_rect(
      aes(x, y, group = linked_group, colour = component, fill = after_scale(alpha(colour, 0.1))),
      expand = unit(2.5, "mm"), radius = unit(2, "mm"), linewidth = 0.4
    ) +
    ggraph::geom_edge_link(edge_colour = "grey45", edge_width = 0.3) +
    ggraph::geom_node_point(
      aes(fill = logFC, size = size),
      shape = 21, colour = "grey25", stroke = 0.2
    ) +
    ggraph::geom_node_point(
      aes(size = size, filter = strong),
      shape = 21, fill = NA, stroke = 0.8
    ) +
    ggraph::geom_node_text(
      aes(label = name, fontface = if_else(strong, "bold.italic", "italic")),
      size = text_mm("dense"), repel = TRUE, seed = SEED, bg.colour = "white", bg.r = 0.12
    ) +
    scale_fill_change(1.5, "log2 FC") +
    scale_size(range = c(1, 4.2), limits = c(0, PI_CAP), name = "−log10 Π") +
    scale_colour_brewer(palette = "Dark2", name = NULL) +
    guides(
      colour = guide_legend(ncol = 1, order = 1, override.aes = list(linewidth = 0.8)),
      fill = if (keys) "colourbar" else "none", size = if (keys) "legend" else "none"
    ) +
    coord_equal(clip = "off") +
    labs(
      title = title,
      subtitle = sprintf(
        "proteins at p ≤ %s joined by physical links; lower with PAS:<br>%d links, %.0f expected",
        ALPHA, density$links, density$links_expected
      )
    ) +
    theme_figure() +
    theme(
      axis.text = element_blank(), axis.title = element_blank(), axis.ticks = element_blank(),
      panel.grid = element_blank(), panel.border = element_blank(), legend.position = "bottom",
      legend.direction = "vertical"
    )
  list(
    plot = plot,
    groups = n_distinct(nodes$linked_group),
    data = select(nodes, gene, linked_group, title, logFC, P.Value, adj.P.Val, pi_score)
  )
}
