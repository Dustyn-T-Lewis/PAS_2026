# Supplementary Figure 1 G: precursors and proteins identified per run, by group, from 01_Filtering.
source(here::here("00_Setup", "Shared_functions", "figures.R"))

inputs <- c(filtering = output_path("01_Processing", "01_Filtering", "precursors_filtered.rds"))
runs <- readRDS(inputs[["filtering"]])$run_qc |>
  select(run, sample_id, group, precursors, proteins) |>
  pivot_longer(c(precursors, proteins), names_to = "unit", values_to = "n") |>
  mutate(
    group = factor(group, FIGURE_GROUPS),
    unit = factor(str_to_sentence(unit), c("Precursors", "Proteins"))
  )

plot <- ggplot(runs, aes(group, n)) +
  group_points(position_jitter(width = 0.15, height = 0, seed = SEED)) +
  facet_wrap(~unit, scales = "free_y") +
  scale_y_continuous(labels = scales::label_comma()) +
  GROUP_AXIS +
  labs(
    x = NULL, y = "Identified per run", title = "Depth per Run", subtitle = "One point per mouse"
  ) +
  theme_figure()

list(plot = plot, data = runs)
