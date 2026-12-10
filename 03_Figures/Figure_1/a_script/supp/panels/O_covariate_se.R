# Supplementary Figure 1O: each protein's standard error of the PAS effect in each comparison
# contrast under each model of panel M (05_Sensitivity; the limma posterior standard error, and the
# baseline's from its 95% interval). Boxes, quartiles; whiskers to 1.5 times the interquartile
# range; outliers not drawn.
source(here::here("03_Figures", "Figure_1", "a_script", "supp", "covariate_models.R"))

proteins <- mutate(sens$covariate_proteins, model = covariate_name(variant))
plot <- ggplot(proteins, aes(unname(CONTRAST_SHORT[contrast]), se, fill = model)) +
  geom_boxplot(outliers = FALSE, linewidth = 0.25, width = 0.8) +
  scale_x_discrete(limits = unname(CONTRAST_SHORT)) +
  scale_fill_manual(values = COVARIATE_COLOURS, guide = "none") +
  labs(x = NULL, y = "standard error, log2", title = "Standard Error by Contrast") +
  theme_figure() +
  theme(panel.grid.major.x = element_blank())

list(
  plot = plot,
  data = summarise(proteins,
    median_se = median(se), q1 = quantile(se, 0.25), q3 = quantile(se, 0.75),
    .by = c(variant, contrast)
  )
)
