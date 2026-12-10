# Figure 2B: the female network. Proteins at p <= 0.05 for PAS against VEH in females, joined by
# STRING v12 physical links (score >= 700) among the detected proteins; linked groups of three or
# more, each in its own cell (06_Networks). A module is named by its strongest over-represented
# GO:BP set (fgsea::fora against the detected proteins, BH within sex). Fill, log2 fold change;
# area, -log10 of the Pi score (p raised to the absolute log2 fold change); ring and bold name,
# protein FDR <= 0.1; hulls, Louvain modules, pink where the module's mean is lower, green higher.
source(here::here("03_Figures", "Figure_2", "a_script", "network_plot.R"))

networks <- readRDS(output_path("02_Statistics", "06_Networks", "networks.rds"))
nodes <- filter(networks$nodes, sex == "female")
names <- networks$module_pathways |>
  filter(top, padj <= ALPHA) |>
  transmute(module, name = short_name(set))
density <- networks$density |>
  filter(contrast == SEX_CONTRASTS[["female"]], proteins_tested == "lower")
plot <- network_plot(
  nodes, filter(networks$edges, sex == "female"), names, "Female Network",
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
