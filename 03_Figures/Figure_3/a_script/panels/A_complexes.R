# Figure 3A: the CORUM complexes whose mouse-level score differs in a comparison contrast
# (01_Fit, p <= 0.05), repeats folded into the strongest (06_Networks). One row per complex, a
# bar per sex: the mean log2 fold change, PAS against VEH, of its measured members; points, the
# members, filled at protein p <= 0.05. Stars are the score test in that sex, not a test of the
# bar: * p <= 0.05, ** FDR <= 0.05 over every scored set.
source(here::here("00_Setup", "Shared_functions", "figures.R"))

networks <- readRDS(output_path("02_Statistics", "06_Networks", "networks.rds"))
sex_of <- set_names(str_to_title(names(SEX_CONTRASTS)), SEX_CONTRASTS)
complexes <- networks$complexes
folded <- complexes |>
  distinct(set, folded_into) |>
  filter(folded_into != set) |>
  count(set = folded_into, name = "folded")
members <- networks$complex_members |>
  mutate(sex = factor(sex_of[contrast], sex_of), significant = P.Value <= ALPHA)
tests <- select(complexes, set, contrast, P.Value, adj.P.Val)
bars <- members |>
  summarise(mean_fc = mean(logFC), measured = n(), .by = c(set, contrast, sex)) |>
  left_join(tests, by = c("set", "contrast")) |>
  left_join(folded, by = "set") |>
  mutate(
    star = case_when(adj.P.Val <= ALPHA ~ "**", P.Value <= ALPHA ~ "*", .default = ""),
    label = sprintf(
      "%s (%d)%s", short_name(str_remove(set, "_\\d+$")), measured,
      if_else(is.na(folded), "", sprintf(" +%d", folded))
    )
  )
rows <- bars |>
  filter(sex == "Female") |>
  arrange(desc(mean_fc)) |>
  pull(label)
bars <- mutate(bars, label = factor(label, rows))
members <- left_join(members, distinct(bars, set, label), by = "set")
LIMIT <- 2.2
dodge <- position_dodge(width = 0.76)
plot <- ggplot(bars, aes(mean_fc, label, fill = sex)) +
  geom_vline(xintercept = 0, linewidth = 0.3) +
  geom_col(position = dodge, width = 0.7, alpha = 0.55) +
  geom_point(
    data = members, aes(logFC, colour = sex, shape = significant),
    position = position_jitterdodge(
      jitter.width = 0, jitter.height = 0.12, dodge.width = 0.76, seed = SEED
    ),
    size = 0.9, stroke = 0.3
  ) +
  geom_text(
    aes(x = if_else(mean_fc < 0, -LIMIT, LIMIT), label = star, group = sex),
    position = dodge, size = text_mm("label"), vjust = 0.75, fontface = "bold"
  ) +
  scale_fill_manual(values = SEX_COLOURS, name = NULL) +
  scale_colour_manual(values = SEX_COLOURS, guide = "none") +
  scale_shape_manual(
    values = c(`TRUE` = 16, `FALSE` = 1), name = NULL,
    labels = c(`TRUE` = sprintf("protein p ≤ %s", ALPHA), `FALSE` = sprintf("p > %s", ALPHA))
  ) +
  scale_x_continuous(limits = c(-LIMIT, LIMIT), oob = scales::squish) +
  labs(
    x = "log2 FC, PAS vs VEH", y = NULL, title = "Protein Complexes Shifted by PAS",
    subtitle = sprintf(
      "bar: member mean; point: one protein<br>score test: * p ≤ %s, ** FDR ≤ %s", ALPHA, ALPHA
    )
  ) +
  theme_figure() +
  theme(panel.grid.major.y = element_blank())

list(
  plot = plot,
  rows = length(rows),
  data = list(
    complexes = complexes,
    members = select(members, set, gene, sex, logFC, P.Value, adj.P.Val)
  )
)
