# Figure 2A: the CORUM complexes whose mouse-level score differs in a comparison contrast
# (01_Fit, p <= 0.05), repeats folded into the strongest (06_Networks). One complex per column
# and a bar per contrast (female, male, treatment x sex): the difference in the complex's
# singscore, PAS minus VEH, or for the interaction the female difference minus the male, with its
# 95% confidence interval (limma). * p <= 0.05, ** FDR <= 0.05 over every scored set. The male
# and interaction bars are pale where fewer than half the complex's members were detected in
# MIN_PELLETS of the ten male pellets, so their male values are model estimates.
source(here::here("00_Setup", "Shared_functions", "figures.R"))

networks <- readRDS(output_path("02_Statistics", "06_Networks", "networks.rds"))
colours <- set_names(CONTRAST_COLOURS[COMPARISON_CONTRASTS], CONTRAST_NAMES[COMPARISON_CONTRASTS])
in_males <- networks$complex_members |>
  filter(contrast == SEX_CONTRASTS[["male"]]) |>
  summarise(seen_in_males = mean(pellets >= MIN_PELLETS), .by = set)
bars <- networks$complexes |>
  filter(folded_into == set) |>
  left_join(in_males, by = "set") |>
  mutate(
    contrast_name = factor(CONTRAST_NAMES[contrast], names(colours)),
    star = case_when(adj.P.Val <= ALPHA ~ "**", P.Value <= ALPHA ~ "*", .default = ""),
    label = sprintf("%s (%d)", short_name(str_remove(set, "_\\d+$")), members),
    measured = contrast == SEX_CONTRASTS[["female"]] | seen_in_males >= 0.5
  )
order <- bars |>
  filter(contrast == SEX_CONTRASTS[["female"]]) |>
  arrange(logFC) |>
  pull(label)
bars <- mutate(bars, label = factor(str_wrap(label, 18), str_wrap(order, 18)))
dodge <- position_dodge(width = 0.82)
plot <- ggplot(bars, aes(label, logFC, fill = contrast_name, alpha = measured)) +
  geom_hline(yintercept = 0, linewidth = 0.3) +
  geom_col(position = dodge, width = 0.76) +
  geom_errorbar(
    aes(ymin = ci_low, ymax = ci_high, group = contrast_name),
    position = dodge, width = 0.25, linewidth = 0.3, alpha = 1
  ) +
  geom_text(
    aes(
      y = if_else(logFC < 0, ci_low, ci_high), label = star, group = contrast_name,
      vjust = if_else(logFC < 0, 1.4, 0.2)
    ),
    position = dodge, size = text_mm("label"), fontface = "bold", alpha = 1
  ) +
  scale_fill_manual(values = colours, name = NULL) +
  scale_alpha_manual(
    values = c(`TRUE` = 1, `FALSE` = 0.3), breaks = FALSE, name = NULL,
    labels = "most members not detected in males"
  ) +
  scale_y_continuous(expand = expansion(mult = 0.12)) +
  labs(
    x = NULL, y = "complex score difference (95% CI)", title = "Protein Complexes Shifted by PAS",
    subtitle = sprintf(
      paste(
        "PAS − VEH per sex, and female − male; \\* p ≤ %s, \\*\\* FDR ≤ %s;",
        "pale: complex not detected in males"
      ),
      ALPHA, ALPHA
    )
  ) +
  theme_figure() +
  theme(
    panel.grid.major.x = element_blank(), legend.position = "top",
    axis.text.x = element_text(angle = 40, hjust = 1, vjust = 1, lineheight = 0.9)
  )

list(
  plot = plot,
  rows = n_distinct(bars$set),
  data = select(
    bars,
    set, contrast, members, logFC, ci_low, ci_high, P.Value, adj.P.Val, seen_in_males
  )
)
