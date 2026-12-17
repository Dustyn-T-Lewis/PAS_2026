# Figure 2A: the CORUM complexes whose mouse-level score differs in a comparison contrast
# (01_Fit, p <= 0.05), repeats folded into the strongest (06_Networks). One complex per column and
# a bar per sex: the difference in the complex's singscore, PAS minus VEH, with its 95% confidence
# interval (limma); * FDR <= 0.05 within the CORUM complexes. A bracket joins the two bars where
# the treatment-by-sex interaction reaches FDR <= 0.05.
source(here::here("00_Setup", "Shared_functions", "figures.R"))

networks <- readRDS(output_path("02_Statistics", "06_Networks", "networks.rds"))
colours <- set_names(CONTRAST_COLOURS[SEX_CONTRASTS], CONTRAST_NAMES[SEX_CONTRASTS])
complexes <- networks$complexes |>
  filter(folded_into == set) |>
  mutate(
    name = short_name(str_remove(set, "_\\d+$")), label = sprintf("%s (%d)", name, members)
  )
complex_order <- complexes |>
  filter(contrast == SEX_CONTRASTS[["female"]]) |>
  arrange(logFC) |>
  pull(label)
complexes <- mutate(complexes, label = factor(label, complex_order))
bars <- complexes |>
  filter(contrast %in% SEX_CONTRASTS) |>
  mutate(
    contrast_name = factor(CONTRAST_NAMES[contrast], names(colours)),
    star = if_else(adj.P.Val <= ALPHA, "*", "")
  )
# Each bracket sits just above the taller of its pair; the bars dodge by a quarter of the width.
dodge <- position_dodge(width = 0.82)
brackets <- complexes |>
  filter(contrast == COMPARISON_CONTRASTS[["sex_difference"]], adj.P.Val <= ALPHA) |>
  select(label) |>
  left_join(summarise(bars, top = max(ci_high), .by = label), by = "label") |>
  mutate(x = as.numeric(label), y = top + 0.02)

plot <- ggplot(bars, aes(label, logFC, fill = contrast_name)) +
  geom_hline(yintercept = 0, linewidth = 0.3) +
  geom_col(position = dodge, width = 0.76) +
  geom_errorbar(aes(ymin = ci_low, ymax = ci_high),
    position = dodge, width = 0.25, linewidth = 0.3
  ) +
  geom_text(
    aes(
      y = if_else(logFC < 0, ci_low, ci_high), label = star, vjust = if_else(logFC < 0, 1.4, 0.2)
    ),
    position = dodge, size = text_mm("label"), fontface = "bold"
  ) +
  ggsignif::geom_signif(
    data = brackets, aes(xmin = x - 0.205, xmax = x + 0.205, annotations = "*", y_position = y),
    manual = TRUE, inherit.aes = FALSE, tip_length = 0.02, textsize = text_mm("label"),
    vjust = 0.4
  ) +
  scale_x_discrete(labels = scales::label_wrap(18)) +
  scale_fill_manual(values = colours, name = NULL) +
  scale_y_continuous(expand = expansion(mult = 0.12)) +
  labs(
    x = NULL, y = "complex score difference (95% CI)",
    title = "CORUM Complex Scores, PAS vs VEH",
    subtitle = sprintf(
      "%d of %d complexes, those at p ≤ %s; \\* %s; bracket: female and male differ (%s)",
      n_distinct(bars$set), networks$settings[["complexes_tested"]], ALPHA, SIG_LABEL, SIG_LABEL
    )
  ) +
  theme_figure() +
  theme(
    panel.grid.major.x = element_blank(), legend.position = "top",
    axis.text.x = element_text(angle = 40, hjust = 1, vjust = 1, lineheight = 0.9)
  )

# Complexes with half or more of their members never detected in a group, for the legend.
mostly_undetected <- complexes |>
  distinct(name, members, pick(starts_with("undetected_"))) |>
  pivot_longer(starts_with("undetected_"), names_to = "group", names_prefix = "undetected_") |>
  filter(value >= members / 2) |>
  mutate(note = sprintf("%s (%d of %d in %s)", name, value, members, GROUP_LABELS[group]))

list(
  plot = plot,
  rows = n_distinct(bars$set),
  undetected_note = paste(mostly_undetected$note, collapse = "; "),
  data = select(
    complexes, set, contrast, members, logFC, ci_low, ci_high, P.Value, adj.P.Val,
    starts_with("undetected_")
  )
)
