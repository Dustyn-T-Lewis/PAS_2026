# Figure 2B: the female network. Proteins at p <= 0.05 for PAS against VEH in females, joined by
# STRING v12 physical links (score >= 700) among the detected proteins, in linked groups of three
# or more (06_Networks). Each group sits in a box coloured by its GO cellular component: the
# component that the most of the group's proteins share, at least two. Fill, log2 fold change;
# area, -log10 of the Pi score (p raised to the absolute log2 fold change); ring and bold name,
# protein FDR <= 0.1.
source(here::here("03_Figures", "Figure_2", "a_script", "network_plot.R"))

network_panel("female", "Female Network", keys = FALSE)
