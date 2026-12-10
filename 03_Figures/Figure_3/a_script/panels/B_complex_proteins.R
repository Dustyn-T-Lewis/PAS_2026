# Figure 3B: the measured proteins of the complexes that pass FDR <= 0.05 in panel A, one protein
# per column within its complex, a bar per sex: log2 fold change, PAS against VEH, with its 95%
# confidence interval (limpa and limma). * protein p <= 0.05, ** FDR <= 0.1. A sex's bar is left
# out where the protein was detected in fewer than MIN_DETECTED of that sex's ten pellets, since
# its value there is the model's estimate for a protein not seen.
source(here::here("00_Setup", "Shared_functions", "figures.R"))

MIN_DETECTED <- 3
networks <- readRDS(output_path("02_Statistics", "06_Networks", "networks.rds"))
sex_of <- set_names(str_to_title(names(SEX_CONTRASTS)), SEX_CONTRASTS)
passing <- networks$complexes |>
  filter(folded_into == set, contrast %in% SEX_CONTRASTS, adj.P.Val <= ALPHA) |>
  arrange(P.Value) |>
  distinct(set) |>
  mutate(complex = short_name(str_remove(set, "_\\d+$")))
proteins <- networks$complex_members |>
  inner_join(passing, by = "set") |>
  mutate(
    sex = factor(sex_of[contrast], sex_of), complex = factor(complex, passing$complex),
    star = case_when(adj.P.Val <= FDR_LOOSE ~ "**", P.Value <= ALPHA ~ "*", .default = ""),
    seen = pellets >= MIN_DETECTED
  ) |>
  mutate(female_fc = logFC[sex == "Female"], .by = c(set, gene)) |>
  arrange(complex, female_fc) |>
  mutate(column = factor(paste(complex, gene, sep = "|"), unique(paste(complex, gene, sep = "|"))))
bars <- filter(proteins, seen)
dodge <- position_dodge2(width = 0.8, preserve = "single")
plot <- ggplot(bars, aes(column, logFC, fill = sex)) +
  geom_hline(yintercept = 0, linewidth = 0.3) +
  geom_col(position = dodge, width = 0.75) +
  geom_errorbar(
    aes(ymin = ci_low, ymax = ci_high),
    position = position_dodge2(width = 0.75, preserve = "single", padding = 0.6), linewidth = 0.25
  ) +
  geom_text(
    aes(
      y = if_else(logFC < 0, ci_low, ci_high), label = star,
      vjust = if_else(logFC < 0, 1.4, 0.2)
    ),
    position = position_dodge2(width = 0.75, preserve = "single"),
    size = text_mm("body"), fontface = "bold"
  ) +
  facet_grid(. ~ complex, scales = "free_x", space = "free_x") +
  scale_x_discrete(labels = \(x) str_remove(x, "^.*\\|")) +
  scale_fill_manual(values = SEX_COLOURS, name = NULL, drop = FALSE) +
  labs(
    x = NULL, y = "log2 FC, PAS vs VEH (95% CI)", title = "Proteins of the Complexes That Pass FDR",
    subtitle = sprintf(
      paste(
        "protein: \\* p ≤ %s, \\*\\* FDR ≤ %s;",
        "no bar: detected in fewer than %d of that sex's 10 pellets"
      ),
      ALPHA, FDR_LOOSE, MIN_DETECTED
    )
  ) +
  theme_figure() +
  theme(
    panel.grid.major.x = element_blank(), legend.position = "none",
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, face = "italic"),
    strip.text = element_text(face = "bold")
  )

list(
  plot = plot,
  complexes = nrow(passing),
  min_detected = MIN_DETECTED,
  data = select(
    proteins,
    complex, set, gene, sex, logFC, ci_low, ci_high, P.Value, adj.P.Val, pellets
  )
)
