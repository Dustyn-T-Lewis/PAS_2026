# Figure 3B: do the changed proteins share complexes? Per sex, the STRING v12 physical links
# (score >= 700) among the proteins lower and among those higher with PAS at p <= 0.05 (bars),
# against the mean of 2,000 draws of as many detected proteins matched on their number of links
# (black line), with the share of draws that reach the observed count (06_Networks). The draws
# shuffle proteins, not mice, so this describes how the changed proteins are arranged.
source(here::here("00_Setup", "Shared_functions", "figures.R"))

networks <- readRDS(output_path("02_Statistics", "06_Networks", "networks.rds"))
sex_of <- set_names(str_to_title(names(SEX_CONTRASTS)), SEX_CONTRASTS)
density <- networks$density |>
  filter(proteins_tested != "all") |>
  mutate(
    sex = factor(sex_of[contrast], sex_of),
    direction = factor(if_else(proteins_tested == "lower", "Down", "Up"), names(DIRECTION_COLOURS)),
    row = sprintf("%s with PAS (%d)", proteins_tested, proteins),
    note = paste("p =", map_chr(signif(p, 1), format, scientific = FALSE))
  )
plot <- ggplot(density, aes(links, row)) +
  geom_col(aes(fill = direction), width = 0.6, alpha = 0.75) +
  geom_errorbar(
    aes(xmin = links_expected, xmax = links_expected),
    width = 0.75, linewidth = 0.6, orientation = "y"
  ) +
  geom_text(aes(label = note), hjust = -0.15, size = text_mm("dense")) +
  facet_grid(sex ~ ., scales = "free_y", switch = "y") +
  scale_fill_manual(values = DIRECTION_COLOURS, guide = "none") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.3))) +
  labs(
    x = "physical links among them", y = NULL, title = "Links Among Changed Proteins",
    subtitle = "bar: links observed; line: expected from<br>degree-matched random proteins"
  ) +
  theme_figure() +
  theme(panel.grid.major.y = element_blank(), strip.placement = "outside")

list(
  plot = plot,
  data = select(density, sex, proteins_tested, proteins, links, links_expected, ratio, p)
)
