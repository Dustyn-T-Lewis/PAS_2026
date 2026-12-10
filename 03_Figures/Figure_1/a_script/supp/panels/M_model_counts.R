# Supplementary Figure 1M: fgsea sets at FDR <= 0.05 per comparison contrast under the main model A
# and the pellet-content models B and C (05_Sensitivity), all sets (not one per overlap group), in
# the full proteome and in MitoCarta. Panel K gives the protein calls under each model.
source(here::here("00_Setup", "Shared_functions", "figures.R"))

inputs <- c(sensitivity = output_path("02_Statistics", "05_Sensitivity", "sensitivity.rds"))
sens <- readRDS(inputs[["sensitivity"]])
UNIVERSES <- c(full = "Full proteome", mito = "MitoCarta")

counts <- sens$set_counts |>
  transmute(
    model,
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
    values = c(A = "grey20", B = "grey55", C = "grey82"), labels = MODEL_NAMES, name = NULL
  ) +
  guides(fill = guide_legend(ncol = 1)) +
  labs(
    x = NULL, y = sprintf("Sets, FDR ≤ %s (all)", ALPHA), title = "Sets Under Each Model",
    subtitle = "fgsea on each model's moderated t"
  ) +
  theme_figure() +
  theme(panel.grid.major.x = element_blank())

list(plot = plot, data = mutate(counts, across(c(contrast, universe), as.character)))
