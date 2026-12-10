# Figure 2, protein complexes and networks: the complexes PAS shifts, in each sex and for the
# treatment-by-sex interaction (A), and the female (B) and male (C) networks of physically linked
# proteins; its legend (03_Figures/figure_legends.txt). Then Supplementary Figure 6 and
# Supplementary Table 2 with the panels' tables and every result of 02_Statistics/06_Networks
# behind them.
source(here::here("00_Setup", "Shared_functions", "figures.R"))
source(here::here("00_Setup", "Shared_functions", "tables.R"))

panels <- run_panels("Figure_2")
networks <- readRDS(output_path("02_Statistics", "06_Networks", "networks.rds"))
plots <- letter_titles(map(panels, "plot"))
networks_row <- (plots$B_female_network | plots$C_male_network) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom", legend.box = "horizontal")
figure <- plots$A_complexes / networks_row + plot_layout(heights = c(1, 1.9))
save_figure(figure, "Figure_2", 200, 215)
figure_legend("Figure_2", values = list(
  alpha = ALPHA, fdr_loose = FDR_LOOSE, complexes = panels$A_complexes$rows,
  min_pellets = MIN_PELLETS,
  modules = panels$B_female_network$modules + panels$C_male_network$modules,
  in_string = networks$mapped[["in_string"]],
  detected = networks$mapped[["detected"]]
))
write_figure_table(c(list(Figure_2 = panels), run_supplements("Figure_2")),
  full = list(
    link_density = networks$density, network_edges = networks$edges,
    module_pathways = networks$module_pathways
  ),
  holds = c(
    link_density = paste(
      "Physical links among the proteins at p ≤ 0.05 per sex against degree-matched draws",
      "(06_Networks)."
    ),
    network_edges = "Every physical link drawn in panels B and C (06_Networks).",
    module_pathways = paste(
      "Every GO:BP set holding two or more proteins of a module, with its over-representation",
      "test (06_Networks); top marks the strongest, which names the module."
    )
  )
)
