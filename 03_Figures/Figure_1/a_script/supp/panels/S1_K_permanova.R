# Supplementary Figure 1 K: the PERMANOVA R² of each design term with and without sv1 fitted first,
# on the same unadjusted distances (04_PCA: adonis2, Euclidean, sequential terms), with its p.
source(here::here("00_Setup", "Shared_functions", "figures.R"))

inputs <- c(pca = output_path("02_Statistics", "04_PCA", "pca.rds"))
pca <- readRDS(inputs[["pca"]])
STATES <- c(design = "Design terms only", sv1 = "sv1 fitted first")
TERMS <- c(
  sv1 = "sv1", sex = "Sex", treatment = "Treatment",
  `sex:treatment` = CONTRAST_SHORT[["treatment_by_sex"]]
)

terms <- bind_rows(
  mutate(pca$permanova, state = "design"), mutate(pca$sv1_permanova, state = "sv1")
) |>
  filter(term %in% names(TERMS)) |>
  mutate(term = factor(TERMS[term], rev(TERMS)), state = factor(state, names(STATES)))

plot <- ggplot(terms, aes(r2, term, fill = state)) +
  geom_col(
    position = position_dodge(width = 0.8, reverse = TRUE, preserve = "single"), width = 0.75
  ) +
  geom_text(aes(label = format_p(p)),
    position = position_dodge(width = 0.8, reverse = TRUE, preserve = "single"),
    hjust = -0.1, size = text_mm("dense"), colour = "grey15"
  ) +
  scale_fill_manual(values = c(design = "grey75", sv1 = "grey20"), labels = STATES, name = NULL) +
  scale_x_continuous(limits = c(0, 0.6), breaks = seq(0, 0.4, 0.2), expand = expansion(0)) +
  labs(
    x = "PERMANOVA R²", y = NULL, title = "Variance Each Term Explains",
    subtitle = sprintf("adonis2, Euclidean, sequential terms, %d permutations", pca$permutations)
  ) +
  theme_figure() +
  theme(panel.grid.major.y = element_blank())

list(
  plot = plot,
  data = transmute(terms,
    model_term = as.character(term), state = as.character(state), df, r2, f, p
  )
)
