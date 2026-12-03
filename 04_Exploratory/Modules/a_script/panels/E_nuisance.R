# Modules E: each eigengene's Pearson r with sv1 (scored before its removal; after
# it, r is zero by construction and not drawn), run depth, the pellet's MitoCarta share and the
# contractile fibre score, both sides centred on the group means (06_Modules); dashed outline p <=
# 0.05.
source(here::here("00_Setup", "Shared_functions", "helpers.R"))

inputs <- c(modules = output_path("01_Processing", "06_Modules", "modules.rds"))
m <- readRDS(inputs[["modules"]])
NUISANCE_LABELS <- c(
  sv1_before = "sv1, before\nremoval", run_depth = "Run depth",
  mito_share = "MitoCarta\nshare", contractile = "Contractile\nscore"
)
guards <- m$guards |>
  filter(nuisance %in% names(NUISANCE_LABELS)) |>
  mutate(
    module = factor(module, rev(m$modules)),
    nuisance = factor(NUISANCE_LABELS[nuisance], NUISANCE_LABELS)
  )

plot <- ggplot(guards, aes(nuisance, module)) +
  geom_tile(aes(fill = r), colour = "white", linewidth = 0.3) +
  geom_tile(
    data = filter(guards, p <= ALPHA), fill = NA, colour = "grey10", linewidth = 0.35,
    linetype = "22", width = 0.92, height = 0.86
  ) +
  geom_text(
    aes(label = str_replace(sprintf("%.2f", r), "^(-?)0\\.", "\\1."), colour = abs(r) > 0.75),
    size = TEXT_MM
  ) +
  scale_fill_distiller(
    palette = "PiYG", direction = 1, limits = c(-1, 1), breaks = c(-1, 0, 1),
    name = "r within group", guide = colour_bar()
  ) +
  scale_colour_manual(values = c(`FALSE` = "grey15", `TRUE` = "white"), guide = "none") +
  scale_x_discrete(position = "top") +
  labs(
    x = NULL, y = NULL, title = "Eigengenes against nuisance variables",
    subtitle = "Pearson r, both sides centred on group means"
  ) +
  theme_figure() +
  theme(panel.grid.major = element_blank())

list(plot = plot, data = filter(m$guards, nuisance %in% names(NUISANCE_LABELS)))
