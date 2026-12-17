# S1 Figure M: the models of the protein fit that change its covariates (05_Sensitivity), every
# model including the four group means: the covariates, residual df, and per comparison contrast
# the median standard error of log2 fold change and its Spearman correlation with the main model.
source(here::here("00_Setup", "Shared_functions", "figures.R"))

sensitivity <- readRDS(output_path("02_Statistics", "05_Sensitivity", "sensitivity.rds"))

models <- sensitivity$models |>
  mutate(
    contrast = CONTRAST_SHORT[contrast],
    covariates = if_else(covariates == "", "none", str_replace_all(covariates, "_", " ")),
    across(c(median_se, rho), \(x) sprintf("%.2f", x))
  ) |>
  pivot_wider(
    names_from = contrast, values_from = c(median_se, rho), names_glue = "{.value} {contrast}"
  ) |>
  rename_with(\(x) str_replace_all(x, c(median_se = "SE", rho = "ρ")))
grob <- gridExtra::tableGrob(
  rename(models, Model = variant, Covariates = covariates, `Residual df` = residual_df),
  rows = NULL,
  theme = gridExtra::ttheme_minimal(
    base_size = type_pt("dense"), base_family = "Helvetica", padding = unit(c(2, 1.2), "mm")
  )
)

plot <- wrap_elements(plot = grob) +
  labs(
    title = "Models of the Protein Fit",
    subtitle = "SE: median standard error of log2 FC; ρ: Spearman with the main model's log2 FC"
  ) +
  theme_figure()

list(plot = plot, data = sensitivity$models)
