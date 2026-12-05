# Supplementary Figure 1 M: how much of each of the first four proteome principal components sex,
# treatment, their interaction, the pellet's MitoCarta share and run depth explain, as R² (04_PCA).
source(here::here("00_Setup", "Shared_functions", "figures.R"))

inputs <- c(pca = output_path("02_Statistics", "04_PCA", "pca.rds"))
pca <- readRDS(inputs[["pca"]])
r2 <- pca$component_r2 |>
  mutate(
    factor = str_replace(factor, "Treatment × sex", CONTRAST_SHORT[["treatment_by_sex"]]),
    pc = factor(pc, unique(pc)), factor = factor(factor, rev(unique(factor)))
  )

plot <- ggplot(r2, aes(pc, factor)) +
  geom_tile(aes(fill = r2), colour = "white", linewidth = 0.4) +
  geom_text(aes(label = sprintf("%.2f", r2), colour = r2 > 0.5), size = text_mm("dense")) +
  scale_fill_gradient(
    low = "grey97", high = "grey25", limits = c(0, 1), breaks = c(0, 0.5, 1), name = "R²",
  ) +
  scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "black"), guide = "none") +
  scale_x_discrete(
    position = "top", expand = expansion(0), labels = \(x) str_replace(x, " ", "\n")
  ) +
  scale_y_discrete(expand = expansion(0)) +
  labs(
    x = NULL, y = NULL, title = "What the Proteome Components Track",
    subtitle = "R² of each factor on each component (its % of variance)"
  ) +
  theme_figure() +
  theme(panel.grid = element_blank())

list(plot = plot, data = mutate(r2, across(c(pc, factor), as.character)))
