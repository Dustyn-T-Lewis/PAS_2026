# Modules D: the signed scale-free fit and mean connectivity by soft-threshold power,
# beside the fit on noise of the same shape, and the power used (06_Modules).
source(here::here("00_Setup", "Shared_functions", "figures.R"))

modules <- readRDS(output_path("01_Processing", "06_Modules", "modules.rds"))
FACETS <- c(fit = "Signed scale-free R²", k = "Mean connectivity")
soft <- bind_rows(
  transmute(modules$soft, power, input = "Proteome", value = signed_r2, facet = FACETS[["fit"]]),
  transmute(modules$soft, power,
    input = "Noise, same shape", value = signed_r2_noise,
    facet = FACETS[["fit"]]
  ),
  transmute(modules$soft, power, input = "Proteome", value = mean_k, facet = FACETS[["k"]])
) |>
  mutate(facet = factor(facet, FACETS))

plot <- ggplot(soft, aes(power, value, colour = input)) +
  geom_hline(
    aes(yintercept = y),
    tibble(facet = factor(FACETS[["fit"]], FACETS), y = modules$settings$rsq_cut),
    linetype = "22", linewidth = 0.3, colour = "grey40"
  ) +
  geom_vline(xintercept = modules$settings$power, linewidth = 0.3, colour = "grey25") +
  geom_line(linewidth = 0.35) +
  geom_point(size = 0.7) +
  facet_wrap(~facet, scales = "free_y") +
  scale_colour_manual(
    values = c(Proteome = "grey10", `Noise, same shape` = "grey65"), name = NULL
  ) +
  labs(
    x = "Soft-threshold power", y = NULL, title = "Soft-Threshold Power",
    subtitle = sprintf(
      "Vertical line: power %d; dashed: R² %.2f", modules$settings$power, modules$settings$rsq_cut
    )
  ) +
  theme_figure()

list(plot = plot, data = modules$soft)
