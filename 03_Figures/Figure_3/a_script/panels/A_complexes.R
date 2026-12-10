# Figure 3A: the CORUM complexes whose mouse-level score differs in a comparison contrast
# (01_Fit, p <= 0.05), repeats folded into the strongest (06_Networks). One complex per column, a
# bar per sex: the difference in the complex's singscore, PAS minus VEH, with its 95% confidence
# interval (limma). * p <= 0.05, ** FDR <= 0.05 over every scored set. (n), measured members.
source(here::here("00_Setup", "Shared_functions", "figures.R"))

networks <- readRDS(output_path("02_Statistics", "06_Networks", "networks.rds"))
sex_of <- set_names(str_to_title(names(SEX_CONTRASTS)), SEX_CONTRASTS)
bars <- networks$complexes |>
  filter(folded_into == set, contrast %in% SEX_CONTRASTS) |>
  mutate(
    sex = factor(sex_of[contrast], sex_of),
    star = case_when(adj.P.Val <= ALPHA ~ "**", P.Value <= ALPHA ~ "*", .default = ""),
    label = sprintf("%s (%d)", short_name(str_remove(set, "_\\d+$")), members)
  )
order <- bars |>
  filter(sex == "Female") |>
  arrange(logFC) |>
  pull(label)
bars <- mutate(bars, label = factor(str_wrap(label, 18), str_wrap(order, 18)))
dodge <- position_dodge(width = 0.8)
plot <- ggplot(bars, aes(label, logFC, fill = sex)) +
  geom_hline(yintercept = 0, linewidth = 0.3) +
  geom_col(position = dodge, width = 0.72) +
  geom_errorbar(
    aes(ymin = ci_low, ymax = ci_high),
    position = dodge, width = 0.25, linewidth = 0.3
  ) +
  geom_text(
    aes(
      y = if_else(logFC < 0, ci_low, ci_high), label = star,
      vjust = if_else(logFC < 0, 1.4, 0.2)
    ),
    position = dodge, size = text_mm("label"), fontface = "bold"
  ) +
  scale_fill_manual(values = SEX_COLOURS, name = NULL) +
  scale_y_continuous(expand = expansion(mult = 0.12)) +
  labs(
    x = NULL, y = "complex score, PAS − VEH (95% CI)", title = "Protein Complexes Shifted by PAS",
    subtitle = sprintf("mouse-level score per complex: * p ≤ %s, ** FDR ≤ %s", ALPHA, ALPHA)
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
    networks$complexes,
    set, folded_into, contrast, members, logFC, ci_low, ci_high, P.Value, adj.P.Val
  )
)
