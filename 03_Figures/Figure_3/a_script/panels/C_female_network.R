# Figure 3C: the female network. Proteins at p <= 0.05 for PAS against VEH in females, joined by
# STRING v12 physical links (score >= 700) among the detected proteins; linked groups of three or
# more, each in its own cell under its hand name (06_Networks). Fill, log2 fold change; area,
# -log10 of the Pi score (p raised to the absolute log2 fold change); ring and bold name, protein
# FDR <= 0.1; hulls, Louvain modules, pink where the module's mean is lower and green where higher.
source(here::here("00_Setup", "Shared_functions", "figures.R"))

networks <- readRDS(output_path("02_Statistics", "06_Networks", "networks.rds"))
nodes <- filter(networks$nodes, sex == "female")
plot <- network_plot(
  nodes, filter(networks$edges, sex == "female"), "Female Network",
  sprintf("%d linked proteins in %d modules", nrow(nodes), n_distinct(nodes$module, na.rm = TRUE))
)

list(
  plot = plot,
  modules = n_distinct(nodes$module, na.rm = TRUE),
  data = select(nodes, gene, module, logFC, P.Value, adj.P.Val, pi_score)
)
