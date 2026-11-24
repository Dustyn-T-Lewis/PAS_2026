# Supplementary Figure 6 D: the signed scale-free fit and mean connectivity by soft-threshold power,
# beside the fit on noise of the same shape, and the power used (06_Modules).
source(here::here("00_Setup", "Shared_functions", "helpers.R"))

inputs <- c(modules = output_path("01_Processing", "06_Modules", "modules.rds"))
m <- readRDS(inputs[["modules"]])
FACETS <- c(fit = "Signed scale-free R²", k = "Mean connectivity")
soft <- bind_rows(
  transmute(m$soft, power, input = "Proteome", value = signed_r2, facet = FACETS[["fit"]]),
  transmute(m$soft, power,
    input = "Noise, same shape", value = signed_r2_noise,
    facet = FACETS[["fit"]]
  ),
  transmute(m$soft, power, input = "Proteome", value = mean_k, facet = FACETS[["k"]])
) |>
  mutate(facet = factor(facet, FACETS))

plot <- ggplot(soft, aes(power, value, colour = input)) +
  geom_hline(
    aes(yintercept = y), tibble(facet = factor(FACETS[["fit"]], FACETS), y = m$settings$rsq_cut),
    linetype = "22", linewidth = 0.3, colour = "grey40"
  ) +
  geom_vline(xintercept = m$settings$power, linewidth = 0.3, colour = "grey25") +
  geom_line(linewidth = 0.35) +
  geom_point(size = 0.7) +
  facet_wrap(~facet, scales = "free_y") +
  scale_colour_manual(
    values = c(Proteome = "grey10", `Noise, same shape` = "grey65"), name = NULL
  ) +
  labs(
    x = "Soft-threshold power", y = NULL, title = "Soft-threshold power",
    subtitle = sprintf(
      "Vertical line: power %d; dashed: R² %.2f", m$settings$power, m$settings$rsq_cut
    )
  ) +
  theme_figure()

list(plot = plot, source = "06_modules.xlsx, sheet soft_threshold")
