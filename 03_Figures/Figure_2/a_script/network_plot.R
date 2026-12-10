# The network drawing Figure 2 panels B and C share. Sources figures.R, so a panel sources this
# file alone.
source(here::here("00_Setup", "Shared_functions", "figures.R"))

# Each linked group laid out alone (Kamada-Kawai) in its own cell of a grid, largest group first,
# so groups never overlap and a small group reads as well as a large one. Returns the node
# positions and each cell's top centre, where its name goes.
grid_layout <- function(net, columns) {
  groups <- igraph::components(net)
  placed <- map(seq_along(groups$csize), \(i) {
    k <- order(-groups$csize)[i]
    nodes <- which(groups$membership == k)
    own <- igraph::layout_with_kk(igraph::induced_subgraph(net, nodes))
    own <- apply(own, 2, \(v) (v - min(v)) / max(diff(range(v)), 1e-9))
    left <- (i - 1) %% columns
    top <- -1.2 * ((i - 1) %/% columns)
    list(
      nodes = tibble(
        node = nodes, x = left + 0.14 + 0.72 * own[, 1], y = top - 0.3 - 0.7 * own[, 2]
      ),
      cell = tibble(group = k, x = left + 0.5, y = top - 0.02)
    )
  })
  nodes <- arrange(list_rbind(map(placed, "nodes")), node)
  list(
    xy = cbind(nodes$x, nodes$y), cells = list_rbind(map(placed, "cell")),
    group = groups$membership
  )
}
# One sex's network: node fill log2 FC, area -log10 of the Pi score, ring and bold name at
# FDR <= FDR_LOOSE; each linked group in its own cell under its modules' names (names: module,
# name), hulls tinted by the direction of the module's mean log2 FC.
PI_CAP <- 6
HULL_TINT <- c(Down = "#F6E4EE", Up = "#E7F1DD")
network_plot <- function(nodes, edges, names, title, subtitle) {
  # ggforce draws the hulls with concaveman and fails without it.
  stopifnot(requireNamespace("concaveman", quietly = TRUE))
  nodes <- nodes |>
    left_join(select(names, module, module_name = name), by = "module") |>
    mutate(
      size = pmin(-log10(pi_score), PI_CAP), strong = adj.P.Val <= FDR_LOOSE,
      tint = HULL_TINT[if_else(mean(logFC) > 0, "Up", "Down")], .by = module
    )
  net <- igraph::graph_from_data_frame(
    edges[c("from", "to", "score")],
    directed = FALSE, vertices = relocate(nodes, gene)
  )
  at <- grid_layout(net, columns = ceiling(igraph::count_components(net) / 2))
  titles <- tibble(group = at$group, name = igraph::V(net)$module_name) |>
    filter(!is.na(name), name != "") |>
    summarise(label = paste(unique(name), collapse = ", "), .by = group) |>
    inner_join(at$cells, by = "group")
  ggraph::ggraph(net, layout = "manual", x = at$xy[, 1], y = at$xy[, 2]) +
    ggforce::geom_mark_hull(
      aes(x, y, group = module, fill = I(tint), filter = !is.na(module)),
      colour = NA, alpha = 1, concavity = 4, expand = unit(2.2, "mm"), radius = unit(1.6, "mm")
    ) +
    geom_text(
      aes(x, y, label = str_wrap(label, 20)), titles,
      size = text_mm("dense"), fontface = "bold", lineheight = 0.9, vjust = 0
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
      size = text_mm("dense"), repel = TRUE, max.overlaps = 40, segment.size = 0.12,
      min.segment.length = 0.3, seed = SEED, bg.colour = "white", bg.r = 0.12, box.padding = 0.12
    ) +
    scale_fill_change(1.5, "log2 FC") +
    scale_size(range = c(1, 4.2), limits = c(0, PI_CAP), name = "−log10 Π") +
    scale_x_continuous(expand = expansion(mult = 0.04)) +
    scale_y_continuous(expand = expansion(mult = c(0.04, 0.14))) +
    labs(title = title, subtitle = subtitle) +
    theme_figure() +
    theme(
      axis.text = element_blank(), axis.title = element_blank(), axis.ticks = element_blank(),
      panel.grid = element_blank(), panel.border = element_blank()
    )
}

# Figure 2B or C, one sex's panel: its network, each module named by its strongest
# over-represented GO:BP set, and the subtitle's links among the lower proteins against chance.
network_panel <- function(sex, title) {
  networks <- readRDS(output_path("02_Statistics", "06_Networks", "networks.rds"))
  nodes <- filter(networks$nodes, .data$sex == .env$sex)
  names <- networks$module_pathways |>
    filter(top, padj <= ALPHA) |>
    transmute(module, name = short_name(set))
  density <- networks$density |>
    filter(contrast == SEX_CONTRASTS[[sex]], proteins_tested == "lower")
  plot <- network_plot(
    nodes, filter(networks$edges, .data$sex == .env$sex), names, title,
    sprintf(
      paste0(
        "proteins at p ≤ %s joined by physical links; lower with PAS:<br>",
        "%d links, %.0f expected by chance"
      ),
      ALPHA, density$links, density$links_expected
    )
  )
  list(
    plot = plot,
    modules = n_distinct(nodes$module, na.rm = TRUE),
    data = nodes |>
      left_join(names, by = "module") |>
      select(gene, module, name, logFC, P.Value, adj.P.Val, pi_score)
  )
}
