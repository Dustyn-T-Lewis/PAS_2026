# Figure 3, protein complexes and networks: the complexes PAS shifts as bars (A), what each
# network module is (B), and the female (C) and male (D) networks of physically linked proteins;
# its legend (03_Figures/figure_legends.txt). Then Supplementary Table 3 with the panels' tables
# and every result of 02_Statistics/06_Networks behind them.
source(here::here("00_Setup", "Shared_functions", "figures.R"))
source(here::here("00_Setup", "Shared_functions", "tables.R"))

panels <- run_panels("Figure_3")
networks <- readRDS(output_path("02_Statistics", "06_Networks", "networks.rds"))
plots <- letter_titles(map(panels, "plot"))
figure <- (plots$A_complexes | plots$B_module_pathways) /
  (plots$C_female_network | plots$D_male_network) +
  plot_layout(heights = c(1, 1.15), guides = "collect") &
  theme(legend.position = "bottom", legend.box = "horizontal")
save_figure(figure, "Figure_3", 200, 225)
figure_legend("Figure_3", values = list(
  alpha = ALPHA, fdr_loose = FDR_LOOSE, complexes = panels$A_complexes$rows,
  modules = panels$B_module_pathways$modules, in_string = networks$mapped[["in_string"]],
  detected = networks$mapped[["detected"]]
))
write_figure_table(list(Figure_3 = panels),
  full = list(
    link_density = networks$density, network_edges = networks$edges,
    module_pathways = networks$module_pathways
  ),
  holds = c(
    link_density = paste(
      "Physical links among the proteins at p ≤ 0.05 per sex against degree-matched draws",
      "(06_Networks)."
    ),
    network_edges = "Every physical link drawn in panels C and D (06_Networks).",
    module_pathways = paste(
      "Every GO:BP and Reactome set holding two or more proteins of a module, with its",
      "over-representation test (06_Networks)."
    )
  )
)
