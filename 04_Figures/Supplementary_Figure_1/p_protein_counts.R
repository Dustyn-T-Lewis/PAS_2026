# Supplementary Figure 1 P: proteins at p <= 0.05 per contrast in the full proteome, split by
# direction, against the number expected if no protein changed (ALPHA of those tested), with the
# share of unchanged proteins (π0, from 01_Fit's limma propTrueNull) and the count at FDR <= 0.05
# above each bar (01_Fit).
source(here::here("00_Setup", "Shared_functions", "helpers.R"))

inputs <- c(fit = output_path("02_Statistics", "01_Fit", "fit.rds"))
fit <- readRDS(inputs[["fit"]])
proteins <- filter(fit$protein_contrasts, universe == "full", contrast %in% COMPARISON_CONTRASTS)
pi0 <- fit$contrast_summary |>
  filter(level == "protein", universe == "full") |>
  transmute(contrast, pi0 = 1 - share_true_effects)
n_tested <- n_distinct(proteins$feature)
chance <- ALPHA * n_tested

counts <- proteins |>
  summarise(
    up = sum(P.Value <= ALPHA & logFC > 0), down = sum(P.Value <= ALPHA & logFC < 0),
    fdr_le_0.05 = sum(adj.P.Val <= ALPHA),
    .by = contrast
  ) |>
  left_join(pi0, by = "contrast") |>
  mutate(contrast = factor(CONTRAST_SHORT[contrast], CONTRAST_SHORT))
bars <- counts |>
  pivot_longer(c(up, down), names_to = "direction", values_to = "n") |>
  mutate(direction = factor(str_to_title(direction), c("Up", "Down")))

plot <- ggplot(bars, aes(contrast, n)) +
  geom_col(aes(fill = direction), width = 0.6) +
  geom_hline(yintercept = chance, linetype = "22", linewidth = 0.3, colour = "grey30") +
  geom_text(
    aes(y = up + down, label = sprintf("FDR hits: %d; π0 = %.2f", fdr_le_0.05, pi0)),
    counts,
    vjust = -0.25, size = TEXT_MM, lineheight = 0.9
  ) +
  scale_fill_manual(values = DIRECTION_COLOURS, name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.3))) +
  labs(
    x = NULL, y = sprintf("Proteins at p ≤ %s", ALPHA), title = "Proteins per contrast",
    subtitle = str_glue(
      "Full proteome; dashed: {round(chance)} (5% of {format(n_tested, big.mark = ',')}) ",
      "expected by chance"
    )
  ) +
  theme_figure() +
  theme(panel.grid.major.x = element_blank())

list(plot = plot, data = mutate(counts, contrast = as.character(contrast), chance = chance))
