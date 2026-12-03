# Supplementary Figure 1 M: how strongly the proteins follow each covariate before and after
# removing sv1, as the median absolute Spearman rho across the 1,962 proteins, against the median
# for a permuted covariate (04_PCA).
source(here::here("00_Setup", "Shared_functions", "helpers.R"))

inputs <- c(pca = output_path("02_Statistics", "04_PCA", "pca.rds"))
pca <- readRDS(inputs[["pca"]])
rho <- mutate(pca$covariate_rho, label = factor(label, rev(label)))

plot <- ggplot(rho, aes(y = label)) +
  geom_vline(xintercept = pca$rho_chance, linetype = "22", linewidth = 0.3, colour = "grey40") +
  annotate("text",
    x = pca$rho_chance, y = Inf, label = sprintf("chance %.2f", pca$rho_chance),
    hjust = -0.08, vjust = 1.2, size = TEXT_MM, colour = "grey30"
  ) +
  geom_segment(aes(x = before, xend = after), colour = "grey60", linewidth = 0.4) +
  geom_point(aes(before, fill = "Before"), shape = 21, size = 2, stroke = 0.25) +
  geom_point(aes(after, fill = "After removing sv1"), shape = 21, size = 2, stroke = 0.25) +
  scale_fill_manual(
    values = c(Before = "grey75", `After removing sv1` = "grey20"),
    breaks = c("Before", "After removing sv1"), name = NULL
  ) +
  scale_x_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
  scale_y_discrete(expand = expansion(add = c(0.6, 1))) +
  labs(
    x = "Median absolute Spearman correlation across proteins", y = NULL,
    title = "How strongly the proteins follow each covariate",
    subtitle = "Dashed: the same median for a permuted covariate"
  ) +
  theme_figure() +
  theme(panel.grid.major.y = element_blank())

list(plot = plot, data = mutate(pca$covariate_rho, chance = pca$rho_chance))
