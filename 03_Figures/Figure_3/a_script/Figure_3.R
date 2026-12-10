# Figure 3, protein complexes and networks: the complexes PAS shifts (A), the proteins of those
# that pass FDR (B), and the female (C) and male (D) networks of physically linked proteins;
# its legend (03_Figures/figure_legends.txt). Then Supplementary Table 3 with the panels' tables
# and every result of 02_Statistics/06_Networks behind them.
source(here::here("00_Setup", "Shared_functions", "figures.R"))
source(here::here("00_Setup", "Shared_functions", "tables.R"))

panels <- run_panels("Figure_3")
networks <- readRDS(output_path("02_Statistics", "06_Networks", "networks.rds"))
plots <- letter_titles(map(panels, "plot"))
networks_row <- (plots$C_female_network | plots$D_male_network) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom", legend.box = "horizontal")
figure <- plots$A_complexes / plots$B_complex_proteins / networks_row +
  plot_layout(heights = c(0.75, 0.75, 1.5))
save_figure(figure, "Figure_3", 200, 255)
figure_legend("Figure_3", values = list(
  alpha = ALPHA, fdr_loose = FDR_LOOSE, complexes = panels$A_complexes$rows,
  passing = panels$B_complex_proteins$complexes,
  min_detected = panels$B_complex_proteins$min_detected,
  modules = panels$C_female_network$modules + panels$D_male_network$modules,
  in_string = networks$mapped[["in_string"]],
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
      "Every GO:BP set holding two or more proteins of a module, with its over-representation",
      "test (06_Networks); top marks the strongest, which names the module."
    )
  )
)
