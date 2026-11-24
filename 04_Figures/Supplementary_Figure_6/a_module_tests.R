# Supplementary Figure 6 A: each co-abundance module (06_Modules) against the comparison contrasts
# and, within each sex, each trait (01_Fit's eigengene tests), as the r-equivalent of the
# least-squares t. Rows are labelled by colour, size and the module's most over-represented set when
# it reaches FDR <= 0.05.
source(here::here("00_Setup", "Shared_functions", "helpers.R"))

inputs <- c(
  modules = output_path("01_Processing", "06_Modules", "modules.rds"),
  fit = output_path("02_Statistics", "01_Fit", "fit.rds")
)
m <- readRDS(inputs[["modules"]])
fit <- readRDS(inputs[["fit"]])
labels <- with(m$summary, set_names(
  sprintf(
    "%s (%d) · %s", module, size, if_else(top_fdr <= ALPHA, set_label(top_set, 36), "unannotated")
  ),
  module
))

cells <- bind_rows(
  transmute(fit$module_contrasts,
    module,
    section = "Contrast", column = CONTRAST_SHORT[contrast], r_equiv, p, fdr
  ),
  transmute(fit$module_associations,
    module,
    section = names(SEX_TRAIT_TONES)[match(sex, SEX_NAMES)], column = TRAIT_SHORT[phenotype],
    r_equiv, p, fdr
  )
) |>
  mutate(
    section = factor(section, c("Contrast", names(SEX_TRAIT_TONES))),
    column = factor(column, unique(c(CONTRAST_SHORT, TRAIT_SHORT))),
    module = factor(module, rev(m$modules)),
    tier = case_when(fdr <= ALPHA ~ "FDR ≤ 0.05", p <= ALPHA ~ "p ≤ 0.05")
  )

plot <- ggplot(cells, aes(column, module)) +
  geom_tile(aes(fill = r_equiv), colour = "white", linewidth = 0.3) +
  geom_tile(
    aes(linetype = tier), filter(cells, !is.na(tier)),
    fill = NA, colour = "grey10", linewidth = 0.4, width = 0.92, height = 0.88
  ) +
  geom_text(
    aes(
      label = str_replace(sprintf("%.2f", r_equiv), "^(-?)0\\.", "\\1."),
      colour = abs(r_equiv) > 0.75
    ),
    size = TEXT_MM
  ) +
  ggh4x::facet_grid2(~section,
    scales = "free_x", space = "free_x",
    strip = contrast_strips(c(Contrast = "Contrast", SEX_TRAIT_TONES))
  ) +
  scale_fill_distiller(
    palette = "PiYG", direction = 1, limits = c(-1, 1), breaks = c(-1, 0, 1),
    name = "r-equivalent", guide = colour_bar()
  ) +
  scale_colour_manual(values = c(`FALSE` = "grey15", `TRUE` = "white"), guide = "none") +
  scale_linetype_manual(
    values = c("FDR ≤ 0.05" = "solid", "p ≤ 0.05" = "22"), na.translate = FALSE, name = NULL
  ) +
  scale_y_discrete(labels = labels) +
  labs(
    x = NULL, y = NULL, title = "Modules against PAS and the phenotypes",
    subtitle = "r-equivalent t / √(t² + df) of each eigengene's least-squares t"
  ) +
  theme_figure() +
  theme(
    panel.grid.major = element_blank(),
    axis.text.x = element_text(
      angle = 90, hjust = 1, vjust = 0.5, face = "bold", colour = "black"
    ),
    strip.text = element_text(size = 5.5), panel.spacing = unit(1, "mm")
  )

list(
  plot = plot,
  data = mutate(cells, across(c(module, section, column), as.character), label = labels[module])
)
