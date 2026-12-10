# Supplementary Figure 1Q: the distribution of raw p for PAS against VEH in females under each
# model of panel M (05_Sensitivity), bins of 0.025; the dashed line is p = 0.05. A flat
# distribution is what no effect gives; a peak near zero is signal.
source(here::here("03_Figures", "Figure_1", "a_script", "supp", "covariate_models.R"))

female <- sens$covariate_proteins |>
  filter(contrast == SEX_CONTRASTS[["female"]]) |>
  mutate(model = covariate_name(variant))
plot <- ggplot(female, aes(P.Value, fill = model)) +
  geom_histogram(binwidth = 0.025, boundary = 0) +
  geom_vline(xintercept = ALPHA, linetype = "dashed", linewidth = 0.3) +
  facet_wrap(~model, nrow = 1, labeller = label_wrap_gen(16)) +
  scale_x_continuous(breaks = c(0, 0.5, 1)) +
  scale_fill_manual(values = COVARIATE_COLOURS, guide = "none") +
  labs(x = "raw p, female contrast", y = "proteins", title = "Female p-Values Under Each Model") +
  theme_figure() +
  theme(strip.text = element_text(size = pt("dense")), panel.spacing = unit(3, "mm"))

list(
  plot = plot,
  data = count(female, variant, bin = cut(P.Value, seq(0, 1, 0.025), include.lowest = TRUE))
)
