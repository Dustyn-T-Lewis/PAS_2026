# Supplementary Figure 1N: each protein's log2 fold change under each model of panel M against the
# baseline's (05_Sensitivity), one point per protein, in each comparison contrast; the line is
# equal change, and each panel prints the Spearman correlation over all proteins.
source(here::here("03_Figures", "Figure_1", "a_script", "supp", "covariate_models.R"))

baseline <- sens$covariate_proteins |>
  filter(variant == "baseline") |>
  select(feature, contrast, baseline = logFC)
points <- sens$covariate_proteins |>
  filter(variant != "baseline") |>
  inner_join(baseline, by = c("feature", "contrast")) |>
  mutate(
    model = covariate_name(variant), contrast = factor(CONTRAST_SHORT[contrast], CONTRAST_SHORT)
  )
rho <- summarise(points, rho = cor(logFC, baseline, method = "spearman"), .by = c(model, contrast))
plot <- ggplot(points, aes(baseline, logFC)) +
  geom_abline(linewidth = 0.25, colour = "grey50") +
  geom_point(aes(colour = model), size = 0.25, alpha = 0.4) +
  geom_text(
    aes(-Inf, Inf, label = sprintf("ρ = %.3f", rho)), rho,
    hjust = -0.1, vjust = 1.4, size = text_mm("dense")
  ) +
  facet_grid(model ~ contrast, labeller = labeller(model = label_wrap_gen(16))) +
  scale_colour_manual(values = COVARIATE_COLOURS, guide = "none") +
  labs(
    x = "log2 FC, baseline", y = "log2 FC, other model",
    title = "Fold Change Against the Baseline"
  ) +
  theme_figure() +
  theme(strip.text.y = element_text(angle = 0, hjust = 0, size = pt("dense")))

list(plot = plot, data = select(rho, model, contrast, rho))
