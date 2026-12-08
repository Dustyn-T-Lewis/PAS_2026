# Supplementary Figure 1 H: the label-blind normalisation benchmark from 02_Quantification.
# Within-group spread (NormalyzerDE's PCV, PMAD, PEV; lower is tighter) per method and universe;
# only methods that keep limpa's standard errors were eligible, and the chosen one is filled.
source(here::here("00_Setup", "Shared_functions", "figures.R"))

inputs <- c(quantification = output_path("01_Processing", "02_Quantification", "proteins.rds"))
# Key order: the method used, the other one allowed, then those that were not.
STATUS <- c("chosen", "eligible", "changes SEs")
benchmark <- readRDS(inputs[["quantification"]])$normalization |>
  pivot_longer(c(pcv, pmad, pev), names_to = "measure", values_to = "spread") |>
  mutate(
    method = factor(method, rev(unique(method))),
    measure = factor(toupper(measure), c("PCV", "PMAD", "PEV")),
    universe = factor(if_else(universe == "full", "Full", "MitoCarta"), c("Full", "MitoCarta")),
    status = case_when(chosen ~ "chosen", eligible ~ "eligible", .default = "changes SEs")
  )

plot <- ggplot(benchmark, aes(spread, method)) +
  geom_point(aes(shape = status, colour = status), size = 1.4, stroke = 0.5) +
  facet_grid(universe ~ measure, scales = "free_x") +
  scale_shape_manual(
    values = c(chosen = 16, eligible = 1, `changes SEs` = 4), breaks = STATUS, name = NULL
  ) +
  scale_colour_manual(
    values = c(chosen = "black", eligible = "black", `changes SEs` = "grey60"), breaks = STATUS,
    name = NULL
  ) +
  scale_x_continuous(breaks = scales::breaks_pretty(2), expand = expansion(mult = 0.3)) +
  labs(
    x = "Within-group spread", y = NULL, title = "Normalisation",
    subtitle = "Lower is tighter; chosen among SE-preserving methods"
  ) +
  theme_figure() +
  theme(strip.text = element_text(size = pt("dense")), panel.spacing.x = unit(6, "mm"))

list(plot = plot, data = select(benchmark, -eligible, -chosen))
