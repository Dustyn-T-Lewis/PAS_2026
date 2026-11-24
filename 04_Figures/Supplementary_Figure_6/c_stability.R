# Supplementary Figure 6 C: how often each module re-forms when the network is rebuilt on four of
# the five mice per group: the best-match Jaccard of each rebuild (06_Modules). Boxes grey, each
# module's colour a swatch by its name, as in panel F.
source(here::here("00_Setup", "Shared_functions", "helpers.R"))

inputs <- c(modules = output_path("01_Processing", "06_Modules", "modules.rds"))
m <- readRDS(inputs[["modules"]])
draws <- mutate(m$stability_draws, module = factor(module, rev(m$modules)))

plot <- ggplot(draws, aes(jaccard, module)) +
  annotate("rect", xmin = m$settings$reform, xmax = 1, ymin = -Inf, ymax = Inf, fill = "grey94") +
  geom_vline(xintercept = m$settings$reform, linetype = "22", linewidth = 0.3, colour = "grey40") +
  geom_boxplot(
    outlier.size = 0.3, linewidth = 0.2, width = 0.65, colour = "grey25", fill = "grey80"
  ) +
  geom_point(aes(-0.04, module, fill = module), distinct(draws, module),
    shape = 22, size = 1.8, stroke = 0.2
  ) +
  scale_fill_identity() +
  scale_x_continuous(limits = c(-0.04, 1), breaks = c(0, 0.5, 1)) +
  coord_cartesian(clip = "off") +
  labs(
    x = "Best-match Jaccard", y = NULL, title = "Do the modules re-form?",
    subtitle = sprintf(
      "%d rebuilds on %d of 5 mice per group; shaded: re-forms", m$settings$n_draws,
      m$settings$per_group
    )
  ) +
  theme_figure() +
  theme(panel.grid.major.y = element_blank())

list(plot = plot, source = "06_modules.xlsx, sheet stability_draws")
