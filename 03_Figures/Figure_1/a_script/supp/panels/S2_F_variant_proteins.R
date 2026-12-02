# Supplementary Figure 2 F: every protein at FDR <= 0.10 in the baseline, its FDR under each variant
# (05_Sensitivity). Tile colour bins the FDR; the text is the log2 FC, so a sign change would show.
source(here::here("00_Setup", "Shared_functions", "helpers.R"))

inputs <- c(sensitivity = output_path("02_Statistics", "05_Sensitivity", "sensitivity.rds"))
sensitivity <- readRDS(inputs[["sensitivity"]])
named <- sensitivity$named
FDR_BINS <- c(sprintf("≤ %.2f", c(ALPHA, FDR_LOOSE, 0.25)), "> 0.25")
# The one variant named by a sample ID, as the reader should see it.
VARIANT_LABELS <- \(x) str_replace(x, "without PAS_M1", "without M PAS mouse 1")

order <- named |>
  filter(variant == "baseline") |>
  arrange(contrast, adj.P.Val)
cells <- named |>
  mutate(
    variant = factor(variant, levels(sensitivity$counts$variant)),
    contrast = factor(contrast, COMPARISON_CONTRASTS),
    row = factor(paste(contrast, feature), rev(paste(order$contrast, order$feature))),
    fdr = cut(adj.P.Val, c(0, ALPHA, FDR_LOOSE, 0.25, 1), FDR_BINS, include.lowest = TRUE)
  )
genes <- set_names(order$gene, paste(order$contrast, order$feature))

plot <- ggplot(cells, aes(variant, row, fill = fdr)) +
  geom_tile(colour = "white", linewidth = 0.5) +
  geom_text(aes(label = sprintf("%.1f", logFC), colour = fdr == FDR_BINS[1]), size = TEXT_MM) +
  scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "black"), guide = "none") +
  ggh4x::facet_grid2(contrast ~ .,
    scales = "free_y", space = "free_y", labeller = as_labeller(CONTRAST_SHORT), switch = "y",
    strip = contrast_strips(y = levels(droplevels(cells$contrast)))
  ) +
  scale_y_discrete(labels = genes) +
  scale_x_discrete(labels = \(x) str_wrap(VARIANT_LABELS(x), 12)) +
  scale_fill_manual(
    values = set_names(c("#4D4D4D", "#999999", "#D9D9D9", "#F5F5F5"), FDR_BINS),
    name = "FDR", drop = FALSE
  ) +
  labs(
    x = NULL, y = NULL, title = "Baseline proteins under each variant",
    subtitle = sprintf("Proteins at FDR ≤ %.2f in the baseline; text: log2 FC", FDR_LOOSE)
  ) +
  theme_figure() +
  theme(
    panel.grid.major = element_blank(), axis.text.y = element_text(face = "italic"),
    strip.placement = "outside"
  ) +
  guides(fill = guide_legend(nrow = 1))

list(plot = plot, data = mutate(named, variant = as.character(variant)))
