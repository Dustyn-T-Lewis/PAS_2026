# Figure 3D: the male network. Proteins at p <= 0.05 for PAS against VEH in males, joined by
# STRING v12 physical links (score >= 700) among the detected proteins; linked groups of three or
# more (06_Networks). Fill, log2 fold change; area, -log10 of the Pi score (p raised to the
# absolute log2 fold change); ring and bold name, protein FDR <= 0.1; grey hulls, Louvain modules
# with their hand names. The subtitle gives the links among the lower and the higher proteins
# against degree-matched draws.
source(here::here("00_Setup", "Shared_functions", "figures.R"))

networks <- readRDS(output_path("02_Statistics", "06_Networks", "networks.rds"))
nodes <- filter(networks$nodes, sex == "male")
plot <- network_plot(
  nodes, filter(networks$edges, sex == "male"),
  filter(networks$density, contrast == SEX_CONTRASTS[["male"]]), "Male Network"
)

list(
  plot = plot,
  data = select(nodes, gene, module, logFC, P.Value, adj.P.Val, pi_score)
)
