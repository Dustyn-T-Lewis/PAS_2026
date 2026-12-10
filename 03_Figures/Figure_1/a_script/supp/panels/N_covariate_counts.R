# Supplementary Figure 1N: proteins at p <= 0.05 and at FDR <= 0.05 in each comparison contrast
# under each model of panel M (05_Sensitivity), full proteome.
source(here::here("03_Figures", "Figure_1", "a_script", "supp", "covariate_models.R"))

counts <- sens$counts |>
  filter(variant %in% names(COVARIATE_NAMES)) |>
  mutate(variant = as.character(variant), model = covariate_name(variant)) |>
  pivot_longer(c(p_le_0.05, fdr_le_0.05), names_to = "tier", values_to = "proteins") |>
  mutate(tier = factor(
    if_else(tier == "p_le_0.05", sprintf("p ≤ %s", ALPHA), sprintf("FDR ≤ %s", ALPHA)),
    sprintf(c("p ≤ %s", "FDR ≤ %s"), ALPHA)
  ))
plot <- ggplot(counts, aes(unname(CONTRAST_SHORT[contrast]), proteins, fill = model)) +
  geom_col(position = position_dodge(0.85), width = 0.8) +
  facet_wrap(~tier, scales = "free_y") +
  scale_x_discrete(limits = unname(CONTRAST_SHORT)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  scale_fill_manual(values = COVARIATE_COLOURS, name = NULL) +
  labs(x = NULL, y = "proteins", title = "Proteins Called") +
  theme_figure() +
  theme(panel.grid.major.x = element_blank())

list(plot = plot, data = select(counts, variant, contrast, tier, proteins))
