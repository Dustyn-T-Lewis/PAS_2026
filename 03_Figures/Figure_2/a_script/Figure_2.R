# Figure 2, protein complexes and networks: the complexes PAS shifts, in each sex and for the
# treatment-by-sex interaction (A), and the female (B) and male (C) networks of physically linked
# proteins; its legend (03_Figures/figure_legends.txt). Then S2 Figure and
# S2 Table with the panels' tables and every result of 02_Statistics/06_Networks
# behind them.
source(here::here("00_Setup", "Shared_functions", "figures.R"))
source(here::here("00_Setup", "Shared_functions", "tables.R"))

panels <- run_panels("Figure_2")
networks <- readRDS(output_path("02_Statistics", "06_Networks", "networks.rds"))
plots <- letter_titles(map(panels, "plot"))
networks_row <- plots$B_female_network | plots$C_male_network
figure <- plots$A_complexes / networks_row + plot_layout(heights = c(1, 1.5))
save_figure(figure, "Figure_2", 200, 215)
figure_legend("Figure_2", values = list(
  alpha = ALPHA, fdr_loose = FDR_LOOSE, complexes = panels$A_complexes$rows,
  tested = networks$settings[["complexes_tested"]],
  by_chance = round(3 * ALPHA * networks$settings[["complexes_tested"]]),
  undetected_note = panels$A_complexes$undetected_note,
  score = networks$settings[["score"]], group_min = networks$settings[["group_min"]],
  draws = format(networks$settings[["draws"]], big.mark = ","),
  groups = panels$B_female_network$groups + panels$C_male_network$groups,
  in_string = networks$mapped[["in_string"]],
  detected = networks$mapped[["detected"]]
))
write_figure_table(c(list(Figure_2 = panels), run_supplement("Figure_2")),
  full = list(
    link_density = networks$density, network_edges = networks$edges
  )
)
