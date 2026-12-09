# Figure 3, protein complexes and networks: the complexes PAS shifts as bars (A), the physical
# links among the changed proteins against chance (B), and the female (C) and male (D) networks;
# its legend (03_Figures/figure_legends.txt). Then Supplementary Table 3 with the panels' tables
# and every result of 02_Statistics/06_Networks behind them.
source(here::here("00_Setup", "Shared_functions", "figures.R"))
source(here::here("00_Setup", "Shared_functions", "tables.R"))

panels <- run_panels("Figure_3")
networks <- readRDS(output_path("02_Statistics", "06_Networks", "networks.rds"))
plots <- letter_titles(map(panels, "plot"))
figure <- (plots$A_complexes + plots$B_link_density + plot_layout(widths = c(1.15, 1))) /
  (plots$C_female_network | plots$D_male_network) +
  plot_layout(heights = c(1, 1.05), guides = "collect") &
  theme(legend.position = "bottom", legend.box = "horizontal")
save_figure(figure, "Figure_3", 200, 205)
figure_legend("Figure_3", values = list(
  alpha = ALPHA, fdr_loose = FDR_LOOSE, complexes = panels$A_complexes$rows,
  modules = panels$C_female_network$modules + panels$D_male_network$modules, in_string = networks$mapped[["in_string"]],
  detected = networks$mapped[["detected"]]
))
write_figure_table(list(Figure_3 = panels),
  full = list(
    network_edges = networks$edges,
    module_pathways = networks$module_pathways
  ),
  holds = c(
    network_edges = "Every physical link drawn in panels C and D (06_Networks).",
    module_pathways = paste(
      "What each module is: every GO:BP and Reactome set holding two or more of its proteins,",
      "with its over-representation test (06_Networks); top marks the strongest."
    )
  )
)
