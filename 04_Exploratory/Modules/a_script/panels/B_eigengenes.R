# Modules B: the eigengene per mouse for the N_SHOWN modules with the smallest
# contrast p, with each group's mean and the three contrast p (06_Modules, 01_Fit).
source(here::here("00_Setup", "Shared_functions", "figures.R"))

modules <- readRDS(output_path("01_Processing", "06_Modules", "modules.rds"))
fit <- readRDS(output_path("02_Statistics", "01_Fit", "fit.rds"))
targets <- readRDS(
  output_path("01_Processing", "02_Quantification", "proteins.rds")
)$proteins$targets
N_SHOWN <- 3

shown <- fit$module_contrasts |>
  slice_min(p, by = module, with_ties = FALSE) |>
  slice_min(p, n = N_SHOWN, with_ties = FALSE) |>
  pull(module)
p_text <- fit$module_contrasts |>
  filter(module %in% shown) |>
  arrange(factor(contrast, COMPARISON_CONTRASTS)) |>
  summarise(
    p_label = paste(sprintf("%s p = %.2f", CONTRAST_SHORT[contrast], p), collapse = "\n"),
    .by = module
  )
points <- as_tibble(modules$eigengenes[, shown, drop = FALSE], rownames = "sample_id") |>
  pivot_longer(-sample_id, names_to = "module", values_to = "eigengene") |>
  left_join(select(targets, sample_id, group), by = "sample_id") |>
  mutate(group = factor(group, FIGURE_GROUPS), module = factor(module, shown))
means <- summarise(points, eigengene = mean(eigengene), .by = c(module, group))

plot <- ggplot(points, aes(group, eigengene)) +
  geom_hline(yintercept = 0, linewidth = 0.2, colour = "grey60") +
  geom_errorbar(aes(ymin = eigengene, ymax = eigengene), means,
    width = 0.55, linewidth = 0.5, colour = "grey15"
  ) +
  group_points(position_jitter(width = 0.12, height = 0, seed = SEED)) +
  geom_text(aes(x = 0.5, y = Inf, label = p_label), mutate(p_text, module = factor(module, shown)),
    hjust = 0, vjust = 1.1, size = text_mm("dense"), lineheight = 0.9, colour = "grey25"
  ) +
  facet_wrap(~module, nrow = 1) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.35))) +
  GROUP_AXIS +
  labs(
    x = NULL, y = "Eigengene", title = "Eigengenes per Mouse",
    subtitle = sprintf("The %d modules with the smallest contrast p; bar: group mean", N_SHOWN)
  ) +
  theme_figure() +
  theme(panel.grid.major.x = element_blank())

list(plot = plot, data = mutate(points, across(c(module, group), as.character)))
