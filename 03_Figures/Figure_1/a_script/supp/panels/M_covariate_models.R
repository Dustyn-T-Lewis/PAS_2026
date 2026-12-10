# Supplementary Figure 1M: the models that change the covariates of the protein fit
# (05_Sensitivity): the baseline (the four group means and sv1), no adjustment, run depth instead
# of sv1, the baseline with the pellet's MitoCarta share, and models B and C. For each, the
# design's terms, its columns, its rank (equal to the columns: every term is estimable) and the
# residual degrees of freedom left from the 20 mice.
source(here::here("03_Figures", "Figure_1", "a_script", "supp", "covariate_models.R"))

designs <- sens$model_designs |>
  mutate(
    model = covariate_name(variant),
    terms = str_replace_all(terms, c("PAS_F \\+ PAS_M \\+ VEH_F \\+ VEH_M" = "groups"))
  )
cells <- designs |>
  transmute(
    model,
    Terms = terms, Columns = as.character(columns), Rank = as.character(rank),
    `Residual df` = as.character(residual_df)
  ) |>
  pivot_longer(-model, names_to = "field") |>
  mutate(field = factor(field, c("Terms", "Columns", "Rank", "Residual df")))
plot <- ggplot(cells, aes(field, factor(model, rev(levels(model))))) +
  geom_tile(aes(fill = I(if_else(as.integer(model) %% 2 == 1, "grey95", "white")))) +
  geom_text(aes(label = value), size = text_mm("dense")) +
  scale_x_discrete(position = "top") +
  labs(x = NULL, y = NULL, title = "Models Compared", subtitle = "groups: the four group means") +
  theme_figure() +
  theme(
    panel.grid = element_blank(), panel.border = element_blank(), axis.ticks = element_blank(),
    axis.text.x = element_text(face = "bold")
  )

list(plot = plot, data = select(designs, variant, terms, columns, rank, residual_df))
