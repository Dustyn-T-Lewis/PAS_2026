# S1 Figure C: the share of each pellet's protein signal from MitoCarta proteins, by
# group, with the sex p from 02_Quantification and the PAS effect within each sex (difference, 95%
# CI and Welch p) from 02_Composition: one row per mouse, then one per test.
source(here::here("00_Setup", "Shared_functions", "figures.R"))

quant <- readRDS(output_path("01_Processing", "02_Quantification", "proteins.rds"))
share <- tibble(
  sample_id = names(quant$pct_mito), pct_mito_signal = unname(quant$pct_mito),
  group = factor(quant$proteins$targets$group, FIGURE_GROUPS)
)
composition <- readRDS(output_path("02_Statistics", "02_Composition", "composition.rds"))
pas_effect <- filter(composition$tests, measure == "mito_share")
label <- paste(
  c(
    paste("Sex", format_p(quant$mito_sex_p)),
    with(pas_effect, sprintf(
      "PAS in %ss %+.1f points (%.1f to %.1f), p = %.2f", sex, difference, ci_low, ci_high, p
    ))
  ),
  collapse = "\n"
) |>
  minus_sign()

plot <- ggplot(share, aes(group, pct_mito_signal)) +
  group_points(position_jitter(width = 0.15, height = 0, seed = SEED)) +
  annotate("text",
    x = 0.5, y = Inf, label = label, hjust = 0, vjust = 1.2, size = text_mm("dense"),
    lineheight = 0.95
  ) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.35))) +
  GROUP_AXIS +
  labs(
    x = NULL, y = "% signal from MitoCarta", title = "Pellet Mitochondrial Share",
    subtitle = "One point per mouse"
  ) +
  theme_figure()

list(plot = plot, data = bind_rows(
  mutate(share, group = as.character(group)),
  tibble(test = "female vs male, Welch", p = quant$mito_sex_p),
  transmute(pas_effect, test = paste("PAS vs VEH in", sex), difference, ci_low, ci_high, p)
))
