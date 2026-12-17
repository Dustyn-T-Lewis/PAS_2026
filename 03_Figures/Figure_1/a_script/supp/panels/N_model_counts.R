# S1 Figure N: fgsea sets at FDR <= 0.05 per comparison contrast under the main model and the
# composition model (05_Sensitivity), every set counted, in the full proteome and in MitoCarta.
# Panel K gives the protein calls under each model.
source(here::here("00_Setup", "Shared_functions", "figures.R"))

sensitivity <- readRDS(output_path("02_Statistics", "05_Sensitivity", "sensitivity.rds"))
UNIVERSES <- c(full = "Full proteome", mito = "MitoCarta")

counts <- sensitivity$set_counts |>
  transmute(
    model = factor(model, names(MODEL_NAMES)),
    contrast = factor(CONTRAST_SHORT[contrast], CONTRAST_SHORT),
    universe = factor(UNIVERSES[universe], UNIVERSES), n = sets_fdr_le_0.05
  )

plot <- ggplot(counts, aes(contrast, n, fill = model)) +
  geom_col(
    position = position_dodge(width = 0.8), width = 0.75, colour = "grey20", linewidth = 0.2
  ) +
  geom_text(aes(label = n),
    position = position_dodge(width = 0.8), vjust = -0.4, size = text_mm("dense")
  ) +
  facet_wrap(~universe, nrow = 1, scales = "free_y") +
  scale_y_continuous(
    breaks = \(x) unique(floor(pretty(x))), expand = expansion(mult = c(0, 0.15))
  ) +
  scale_fill_manual(
    values = c(main = "grey20", composition = "grey70"), labels = MODEL_NAMES, name = NULL
  ) +
  guides(fill = guide_legend(ncol = 1)) +
  labs(
    x = NULL, y = sprintf("Sets, FDR ≤ %s (all)", ALPHA), title = "Sets Under Each Model",
    subtitle = "fgsea on each model's moderated t"
  ) +
  theme_figure() +
  theme(panel.grid.major.x = element_blank())

list(plot = plot, data = mutate(counts, across(c(model, contrast, universe), as.character)))
