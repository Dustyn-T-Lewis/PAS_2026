# Supplementary Figure 1H: every full-proteome protein in each comparison contrast, log2 FC against
# -log10 p (01_Fit), proteins at p <= 0.05 in light up or down tones and at FDR <= 0.05 in full
# tones and named. Each strip gives the counts at p <= 0.05 by direction, the count at FDR <= 0.05
# and the share of unchanged proteins (pi0, limma propTrueNull). Every protein is in Supplementary
# Table 1's protein_contrasts, so the panel writes no sheet of its own.
source(here::here("00_Setup", "Shared_functions", "figures.R"))

inputs <- c(fit = output_path("02_Statistics", "01_Fit", "fit.rds"))
fit <- readRDS(inputs[["fit"]])
pi0 <- fit$contrast_summary |>
  filter(level == "protein", universe == "full") |>
  transmute(contrast, pi0 = 1 - share_true_effects)
proteins <- fit$protein_contrasts |>
  filter(universe == "full", contrast %in% COMPARISON_CONTRASTS) |>
  mutate(
    direction = if_else(logFC > 0, "Up", "Down"),
    tier = case_when(
      adj.P.Val <= ALPHA ~ paste0(direction, ", FDR ≤ ", ALPHA),
      P.Value <= ALPHA ~ paste0(direction, ", p ≤ ", ALPHA),
      .default = "not significant"
    )
  ) |>
  arrange(desc(P.Value))
strips <- proteins |>
  summarise(
    up = sum(P.Value <= ALPHA & logFC > 0), down = sum(P.Value <= ALPHA & logFC < 0),
    fdr = sum(adj.P.Val <= ALPHA), .by = contrast
  ) |>
  left_join(pi0, by = "contrast") |>
  mutate(strip = sprintf(
    "%s: %d up, %d down at p ≤ %s\n%d at FDR ≤ %s; π0 %.2f",
    CONTRAST_SHORT[contrast], up, down, ALPHA, fdr, ALPHA, pi0
  ))
n_tested <- n_distinct(proteins$feature)
# Down in magenta and up in green, the ends of the grids' PiYG scale, so direction never borrows a
# group's orange or blue. In key order: down from full to light tone, then up from light to full.
DIRECTION_COLOURS <- c(Down = "#C51B7D", Up = "#4D9221")
TIER_COLOURS <- set_names(
  c(DIRECTION_COLOURS[["Down"]], "#F1B6DA", "#B8E186", DIRECTION_COLOURS[["Up"]], "grey80"),
  c(
    paste0("Down, ", c("FDR", "p"), " ≤ ", ALPHA), paste0("Up, ", c("p", "FDR"), " ≤ ", ALPHA),
    "not significant"
  )
)
proteins <- mutate(proteins, contrast = factor(contrast, COMPARISON_CONTRASTS))

plot <- ggplot(proteins, aes(logFC, -log10(P.Value))) +
  geom_hline(yintercept = -log10(ALPHA), linetype = "22", linewidth = 0.25, colour = "grey50") +
  geom_point(aes(colour = tier), size = 0.5, stroke = 0) +
  geom_point(aes(fill = tier), filter(proteins, adj.P.Val <= ALPHA),
    shape = 21, size = 1.6, colour = "black", stroke = 0.3, show.legend = FALSE
  ) +
  ggrepel::geom_text_repel(
    aes(label = gene), filter(proteins, adj.P.Val <= ALPHA),
    size = text_mm("dense"), fontface = "italic", segment.size = 0.2, min.segment.length = 0,
    max.overlaps = Inf, seed = SEED
  ) +
  ggh4x::facet_wrap2(~contrast,
    nrow = 1, labeller = as_labeller(deframe(select(strips, contrast, strip))),
    strip = block_strips(strong(CONTRAST_SHORT[COMPARISON_CONTRASTS]))
  ) +
  scale_colour_manual(values = TIER_COLOURS, breaks = names(TIER_COLOURS), name = NULL) +
  scale_fill_manual(values = TIER_COLOURS, guide = "none") +
  guides(colour = guide_legend(nrow = 1, override.aes = list(size = 1.5))) +
  labs(
    x = "log2 fold change", y = "-log10 p", title = "Volcano Plots",
    subtitle = sprintf(
      "Full proteome; dashed: p = %s, which %s of the %s proteins would pass by chance",
      ALPHA, round(ALPHA * n_tested), format(n_tested, big.mark = ",")
    )
  ) +
  theme_figure() +
  theme(strip.text = element_text(size = pt("dense")))

list(plot = plot)
