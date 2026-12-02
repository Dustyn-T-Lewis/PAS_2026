# Supplementary Figure 2 C: calls per comparison contrast under the main model A and the
# pellet-content models B and C (05_Sensitivity): proteins at FDR <= 0.05 and <= 0.10 in the full
# proteome, and fgsea sets at FDR <= 0.05 in the full proteome and in MitoCarta.
source(here::here("00_Setup", "Shared_functions", "helpers.R"))

inputs <- c(sensitivity = output_path("02_Statistics", "05_Sensitivity", "sensitivity.rds"))
sens <- readRDS(inputs[["sensitivity"]])
MEASURES <- c(
  fdr_le_0.05 = "Proteins, FDR ≤ 0.05", fdr_le_0.10 = "Proteins, FDR ≤ 0.10",
  full = "Full-proteome sets, FDR ≤ 0.05", mito = "MitoCarta sets, FDR ≤ 0.05"
)

proteins <- sens$counts |>
  filter(variant %in% c("baseline", "model B", "model C")) |>
  transmute(
    model = if_else(variant == "baseline", "A", str_remove(variant, "model ")), contrast,
    fdr_le_0.05, fdr_le_0.10
  ) |>
  pivot_longer(c(fdr_le_0.05, fdr_le_0.10), names_to = "measure", values_to = "n")
sets <- transmute(sens$set_counts, model, contrast, measure = universe, n = sets_fdr_le_0.05)
counts <- bind_rows(proteins, sets) |>
  mutate(
    measure = factor(MEASURES[measure], MEASURES),
    contrast = factor(CONTRAST_SHORT[contrast], CONTRAST_SHORT)
  )

plot <- ggplot(counts, aes(contrast, n, fill = model)) +
  geom_col(
    position = position_dodge(width = 0.8), width = 0.75, colour = "grey20", linewidth = 0.2
  ) +
  geom_text(aes(label = n),
    position = position_dodge(width = 0.8), vjust = -0.4, size = TEXT_MM
  ) +
  facet_wrap(~measure, nrow = 1, scales = "free_y") +
  scale_y_continuous(
    breaks = \(x) unique(floor(pretty(x))), expand = expansion(mult = c(0, 0.15))
  ) +
  scale_fill_manual(values = MODEL_COLOURS, labels = MODEL_NAMES, name = NULL) +
  guides(fill = guide_legend(nrow = 1)) +
  labs(
    x = NULL, y = "Count", title = "Calls per contrast under each model",
    subtitle = str_glue(
      "{format(max(sens$counts$tests), big.mark = ',')} proteins; fgsea on each model's moderated t"
    )
  ) +
  theme_figure() +
  theme(panel.grid.major.x = element_blank(), strip.text = element_text(size = 5.5))

list(plot = plot, data = mutate(counts, across(c(measure, contrast), as.character)))
