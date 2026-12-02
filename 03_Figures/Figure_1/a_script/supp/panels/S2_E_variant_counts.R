# Supplementary Figure 2 E: how many proteins each sensitivity variant finds per contrast, against
# the baseline (05_Sensitivity). Each cell holds the count; its teal is the absolute log2 ratio to
# the baseline (one added to both), so a cell darkens the further the variant moves from the
# baseline. Teal, not grey, as panel F's greys bin an FDR.
source(here::here("00_Setup", "Shared_functions", "helpers.R"))

inputs <- c(sensitivity = output_path("02_Statistics", "05_Sensitivity", "sensitivity.rds"))
sensitivity <- readRDS(inputs[["sensitivity"]])
top_n <- sensitivity$top_n
METRICS <- c(
  p_le_0.05 = paste("p ≤", ALPHA), fdr_le_0.10 = sprintf("FDR ≤ %.2f", FDR_LOOSE),
  fdr_le_0.05 = paste("FDR ≤", ALPHA), top_shared = paste("Top", top_n, "kept")
)
RATIO_CAP <- 2.5
# The one variant named by a sample ID, as the reader should see it.
VARIANT_LABELS <- \(x) str_replace(x, "without PAS_M1", "without M PAS mouse 1")

cells <- sensitivity$counts |>
  pivot_longer(all_of(names(METRICS)), names_to = "metric", values_to = "n") |>
  mutate(
    ratio = abs(log2((n + 1) / (n[variant == "baseline"] + 1))),
    .by = c(contrast, metric)
  ) |>
  mutate(
    metric = factor(METRICS[metric], METRICS),
    contrast = factor(contrast, COMPARISON_CONTRASTS),
    variant = factor(variant, rev(levels(variant)))
  )

plot <- ggplot(cells, aes(metric, variant, fill = ratio)) +
  geom_tile(colour = "white", linewidth = 0.5) +
  geom_text(aes(label = n, colour = ratio > RATIO_CAP / 2), size = TEXT_MM) +
  scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "black"), guide = "none") +
  ggh4x::facet_wrap2(~contrast,
    nrow = 1, labeller = as_labeller(CONTRAST_SHORT),
    strip = contrast_strips(COMPARISON_CONTRASTS)
  ) +
  scale_fill_gradient(
    low = "grey97", high = "#01665E", limits = c(0, RATIO_CAP), breaks = 0:2,
    oob = scales::squish, name = "Absolute log2 ratio to baseline", guide = colour_bar()
  ) +
  scale_x_discrete(labels = scales::label_wrap(9)) +
  scale_y_discrete(labels = VARIANT_LABELS) +
  labs(
    x = NULL, y = NULL, title = "Protein results under each variant",
    subtitle = sprintf(
      "%s proteins; top %d kept: of the baseline's %d smallest p",
      format(max(sensitivity$counts$tests), big.mark = ","), top_n, top_n
    )
  ) +
  theme_figure() +
  theme(panel.grid.major = element_blank())

list(plot = plot, data = mutate(sensitivity$counts, variant = as.character(variant)))
