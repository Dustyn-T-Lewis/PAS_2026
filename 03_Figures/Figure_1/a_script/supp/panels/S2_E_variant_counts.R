# Supplementary Figure 2 E: how many proteins each sensitivity variant and model finds per
# contrast, against the baseline (05_Sensitivity). Each cell holds the count, shaded by its log2
# ratio to the baseline's (one added to both): teal where the variant finds more, brown where it
# finds fewer.
source(here::here("00_Setup", "Shared_functions", "figures.R"))

inputs <- c(sensitivity = output_path("02_Statistics", "05_Sensitivity", "sensitivity.rds"))
sensitivity <- readRDS(inputs[["sensitivity"]])
top_n <- sensitivity$top_n
METRICS <- c(
  p_le_0.05 = paste("p ≤", ALPHA), fdr_le_0.10 = sprintf("FDR ≤ %.2f", FDR_LOOSE),
  fdr_le_0.05 = paste("FDR ≤", ALPHA), top_shared = paste("Top", top_n, "kept")
)
RATIO_CAP <- 2.5

cells <- sensitivity$counts |>
  pivot_longer(all_of(names(METRICS)), names_to = "metric", values_to = "n") |>
  mutate(
    ratio = log2((n + 1) / (n[variant == "baseline"] + 1)),
    .by = c(contrast, metric)
  ) |>
  mutate(
    metric = factor(METRICS[metric], METRICS),
    contrast = factor(contrast, COMPARISON_CONTRASTS),
    variant = factor(variant, rev(levels(variant)))
  )

plot <- ggplot(cells, aes(metric, variant, fill = ratio)) +
  geom_tile(colour = "white", linewidth = 0.5) +
  geom_text(aes(label = n, colour = abs(ratio) > RATIO_CAP / 2), size = text_mm("dense")) +
  scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "black"), guide = "none") +
  ggh4x::facet_wrap2(~contrast,
    nrow = 1, labeller = as_labeller(CONTRAST_SHORT),
    strip = block_strips(strong(CONTRAST_SHORT[COMPARISON_CONTRASTS]))
  ) +
  scale_fill_distiller(
    palette = "BrBG", direction = 1, limits = c(-RATIO_CAP, RATIO_CAP), breaks = -2:2,
    oob = scales::squish, name = "log2 ratio to baseline"
  ) +
  scale_x_discrete(guide = guide_axis(angle = 90)) +
  scale_y_discrete(labels = variant_label) +
  labs(
    x = NULL, y = NULL, title = "Protein Results Under Each Variant",
    subtitle = sprintf(
      "%s proteins; top %d kept: of the baseline's %d smallest p",
      format(max(sensitivity$counts$tests), big.mark = ","), top_n, top_n
    )
  ) +
  theme_figure() +
  theme(panel.grid.major = element_blank())

list(plot = plot, data = mutate(sensitivity$counts, variant = as.character(variant)))
