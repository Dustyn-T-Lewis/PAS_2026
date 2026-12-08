# Supplementary Figure 1 I: the share of each pellet's protein signal from MitoCarta proteins, by
# group, with the sex p from 02_Quantification and the PAS effect within each sex (difference, 95%
# CI and Welch p) from 02_Composition: one row per mouse, then one per test.
source(here::here("00_Setup", "Shared_functions", "figures.R"))

inputs <- c(
  quantification = output_path("01_Processing", "02_Quantification", "proteins.rds"),
  composition = output_path("02_Statistics", "02_Composition", "composition.rds")
)
quant <- readRDS(inputs[["quantification"]])
share <- mutate(quant$mito_share, group = factor(group, FIGURE_GROUPS))
sex_p <- filter(quant$mito_share_tests, factor == "sex")$p_value
within <- filter(readRDS(inputs[["composition"]])$tests, measure == "mito_share")
label <- paste(
  c(
    paste("Sex", format_p(sex_p)),
    with(within, sprintf(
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
  select(quant$mito_share, sample_id, group, pct_mito_signal),
  transmute(filter(quant$mito_share_tests, factor == "sex"),
    test = "female vs male, Welch",
    p = p_value
  ),
  transmute(within, test = paste("PAS vs VEH in", sex), difference, ci_low, ci_high, p)
))
