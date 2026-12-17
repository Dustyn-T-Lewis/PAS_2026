# Figure 2B: the female network. Proteins at p <= 0.05 for PAS against VEH in females, joined by
# STRING v12 physical links (score >= 700) among the detected proteins, in linked groups of three
# or more (06_Networks). Each group's hull is titled by the GO cellular component holding most of
# it, a label rather than a test. Fill, log2 fold change; area, -log10 of the Pi score (p raised to
# the absolute log2 fold change); ring and bold name, protein FDR <= 0.1; hulls pink where the
# group's mean is lower, green higher.
source(here::here("03_Figures", "Figure_2", "a_script", "network_plot.R"))

network_panel("female", "Female Network", keys = FALSE)
