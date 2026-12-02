# Supplementary Figure 1 D: every phenotype value per mouse, by group, with the group mean as a bar
# (01_Fit's phenotype table, as measured), each trait's unit in its header.
source(here::here("00_Setup", "Shared_functions", "helpers.R"))

inputs <- c(fit = output_path("02_Statistics", "01_Fit", "fit.rds"))
values <- readRDS(inputs[["fit"]])$phenotypes |>
  pivot_longer(all_of(PHENOTYPES), names_to = "phenotype", values_to = "value") |>
  filter(!is.na(value)) |>
  mutate(
    group = factor(group, FIGURE_GROUPS),
    trait = factor(
      sprintf("%s\n(%s)", TRAIT_SHORT[phenotype], TRAIT_UNITS[phenotype]),
      sprintf("%s\n(%s)", TRAIT_SHORT, TRAIT_UNITS)
    )
  )

plot <- ggplot(values, aes(group, value)) +
  stat_summary(fun = mean, geom = "crossbar", width = 0.5, linewidth = 0.25, colour = "grey30") +
  group_points(position_jitter(width = 0.12, height = 0, seed = SEED)) +
  facet_wrap(~trait, nrow = 2, scales = "free_y") +
  GROUP_AXIS +
  labs(
    x = NULL, y = "Value as measured (unit in header)", title = "Phenotype values",
    subtitle = "One point per mouse; bar: group mean"
  ) +
  theme_figure() +
  theme(strip.text = element_text(size = 5.5), legend.position = "none")

list(plot = plot, data = select(values, mouse, group, sex, treatment, phenotype, value))
