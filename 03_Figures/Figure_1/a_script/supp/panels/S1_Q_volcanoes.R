# Supplementary Figure 1 Q: every full-proteome protein in each comparison contrast, log2 FC against
# -log10 p (01_Fit), proteins at p <= 0.05 in light up or down tones and at FDR <= 0.05 in full
# tones and named.
source(here::here("00_Setup", "Shared_functions", "helpers.R"))

inputs <- c(fit = output_path("02_Statistics", "01_Fit", "fit.rds"))
proteins <- readRDS(inputs[["fit"]])$protein_contrasts |>
  filter(universe == "full", contrast %in% COMPARISON_CONTRASTS) |>
  mutate(
    contrast = factor(CONTRAST_SHORT[contrast], CONTRAST_SHORT),
    direction = if_else(logFC > 0, "Up", "Down"),
    tier = case_when(
      adj.P.Val <= ALPHA ~ paste0(direction, ", FDR ≤ ", ALPHA),
      P.Value <= ALPHA ~ paste0(direction, ", p ≤ ", ALPHA),
      .default = "not significant"
    )
  ) |>
  arrange(desc(P.Value))
TIER_COLOURS <- c(
  set_names(DIRECTION_COLOURS, paste0(names(DIRECTION_COLOURS), ", FDR ≤ ", ALPHA)),
  set_names(c("#F1B6DA", "#B8E186"), paste0(names(DIRECTION_COLOURS), ", p ≤ ", ALPHA)),
  `not significant` = "grey80"
)[c(1, 3, 4, 2, 5)]

plot <- ggplot(proteins, aes(logFC, -log10(P.Value))) +
  geom_hline(yintercept = -log10(ALPHA), linetype = "22", linewidth = 0.25, colour = "grey50") +
  geom_point(aes(colour = tier), size = 0.5, stroke = 0) +
  geom_point(aes(fill = tier), filter(proteins, adj.P.Val <= ALPHA),
    shape = 21, size = 1.6, colour = "black", stroke = 0.3, show.legend = FALSE
  ) +
  ggrepel::geom_text_repel(
    aes(label = gene), filter(proteins, adj.P.Val <= ALPHA),
    size = TEXT_MM, fontface = "italic", segment.size = 0.2, min.segment.length = 0,
    max.overlaps = Inf, seed = SEED
  ) +
  ggh4x::facet_wrap2(~contrast, nrow = 1, strip = contrast_strips(COMPARISON_CONTRASTS)) +
  scale_colour_manual(values = TIER_COLOURS, breaks = names(TIER_COLOURS), name = NULL) +
  scale_fill_manual(values = TIER_COLOURS, guide = "none") +
  guides(colour = guide_legend(nrow = 1, override.aes = list(size = 1.5))) +
  labs(
    x = "log2 fold change", y = "-log10 p", title = "Volcano plots",
    subtitle = "Full proteome; dashed: p = 0.05; named: FDR ≤ 0.05"
  ) +
  theme_figure()

list(
  plot = plot,
  data = proteins |>
    filter(P.Value <= ALPHA) |>
    transmute(contrast = as.character(contrast), feature, gene, logFC, p = P.Value, fdr = adj.P.Val)
)
