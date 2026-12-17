# Modules E: each eigengene's Pearson r with sv1 (scored before its removal; after
# it, r is zero by construction and not drawn), run depth, the pellet's MitoCarta share and the
# contractile fibre score, both sides centred on the group means (06_Modules); dashed outline p <=
# 0.05.
source(here::here("00_Setup", "Shared_functions", "figures.R"))

modules <- readRDS(output_path("01_Processing", "06_Modules", "modules.rds"))
NUISANCE_LABELS <- c(
  sv1_before = "sv1, before\nremoval", run_depth = "Run depth",
  mito_share = "MitoCarta\nshare", contractile = "Contractile\nscore"
)
guards <- modules$guards |>
  filter(nuisance %in% names(NUISANCE_LABELS)) |>
  mutate(
    module = factor(module, rev(modules$modules)),
    nuisance = factor(NUISANCE_LABELS[nuisance], NUISANCE_LABELS)
  )

plot <- ggplot(guards, aes(nuisance, module)) +
  geom_tile(aes(fill = r), colour = "white", linewidth = 0.3) +
  geom_tile(
    data = filter(guards, p <= ALPHA), fill = NA, colour = "grey10", linewidth = 0.35,
    linetype = "22", width = 0.92, height = 0.86
  ) +
  geom_text(
    aes(label = drop_zero(r), colour = I(if_else(abs(r) > 0.75, "white", "grey15"))),
    size = text_mm("dense")
  ) +
  scale_fill_change(1, "r within group") +
  scale_x_discrete(position = "top") +
  labs(
    x = NULL, y = NULL, title = "Eigengenes Against Nuisance Variables",
    subtitle = "Pearson r, both sides centred on group means"
  ) +
  theme_figure() +
  theme(panel.grid.major = element_blank())

list(plot = plot, data = filter(modules$guards, nuisance %in% names(NUISANCE_LABELS)))
