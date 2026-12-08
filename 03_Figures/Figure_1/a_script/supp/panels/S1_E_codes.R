# Supplementary Figure 1 E: the codes every figure uses for groups, contrasts and traits, with each
# trait's full name and unit (00_Setup/Input's dictionary), as a table in two columns. The sheet
# adds the name each code has in the full-results sheets of Supplementary Tables 1 and 2.
source(here::here("00_Setup", "Shared_functions", "figures.R"))

TRAIT_NAMES <- c(
  csa_mean = "Mean myofibre cross-sectional area (unit assumed)",
  capillary_density = "Capillary density (per fibre or per area not stated)",
  satellite_cells_per_fiber = "Satellite cells per myofibre",
  conductance_sol_pyr = "Respiratory conductance, soleus, pyruvate + malate",
  conductance_pla_pyr = "Respiratory conductance, plantaris, pyruvate + malate",
  conductance_sol_oct = "Respiratory conductance, soleus, octanoylcarnitine + malate"
)
codes <- bind_rows(
  tibble(
    side = 1, kind = "Groups", code = GROUP_LABELS[FIGURE_GROUPS],
    meaning = c("Female, vehicle", "Female, PAS", "Male, vehicle", "Male, PAS"), unit = "",
    full_name = FIGURE_GROUPS
  ),
  tibble(
    side = 1, kind = "Contrasts", code = CONTRAST_SHORT,
    meaning = c(
      "PAS vs VEH in females", "PAS vs VEH in males",
      "Treatment × sex: the female PAS effect minus the male"
    ),
    unit = "", full_name = names(CONTRAST_SHORT)
  ),
  tibble(
    side = 2, kind = "Traits", code = TRAIT_SHORT, meaning = TRAIT_NAMES[names(TRAIT_SHORT)],
    unit = TRAIT_UNITS, full_name = names(TRAIT_SHORT)
  )
) |>
  mutate(line = row_number() + match(kind, unique(kind)) - 1, .by = side)
headers <- summarise(codes, line = min(line) - 1, .by = c(side, kind))
# Each side's columns (code, meaning, unit) start at these x, in a 0 to 2.45 frame.
COLUMN_X <- list(code = c(0, 0.8), meaning = c(0.16, 1.03), unit = c(NA, 2.06))
cells <- codes |>
  pivot_longer(c(code, meaning, unit), names_to = "column", values_to = "text") |>
  filter(text != "") |>
  mutate(x = map2_dbl(column, side, \(column, side) COLUMN_X[[column]][side]))
headers <- bind_rows(
  transmute(headers, x = COLUMN_X$code[side], line, text = kind),
  tibble(x = COLUMN_X$unit[2], line = min(headers$line), text = "Unit")
)

plot <- ggplot(cells, aes(x, -line, label = text)) +
  geom_text(aes(fontface = if_else(column == "code", "bold", "plain")),
    hjust = 0, size = text_mm("dense")
  ) +
  geom_text(
    data = headers, hjust = 0, size = text_mm("dense"), fontface = "bold", colour = "grey40"
  ) +
  scale_x_continuous(limits = c(0, 2.45), expand = expansion(0)) +
  scale_y_continuous(expand = expansion(add = 0.6)) +
  labs(title = "Codes", subtitle = "As every figure prints them") +
  theme_figure() +
  theme(
    axis.text = element_blank(), axis.title = element_blank(), panel.grid.major = element_blank(),
    panel.border = element_blank(),
    axis.ticks = element_blank()
  )

list(plot = plot, data = select(codes, kind, code, meaning, unit, full_name))
