# Modules A: each co-abundance module (06_Modules) against the comparison contrasts
# and, within each sex, each trait (01_Fit's eigengene tests), as the r-equivalent of the
# least-squares t. Rows are labelled by colour, size and the module's most over-represented set when
# it reaches FDR <= 0.05.
source(here::here("00_Setup", "Shared_functions", "figures.R"))

modules <- readRDS(output_path("01_Processing", "06_Modules", "modules.rds"))
fit <- readRDS(output_path("02_Statistics", "01_Fit", "fit.rds"))
labels <- with(modules$summary, set_names(
  sprintf(
    "%s (%d) · %s", module, size, if_else(top_fdr <= ALPHA, short_name(top_set), "unannotated")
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
    section = TRAIT_BLOCKS[sex], column = TRAIT_SHORT[phenotype],
    r_equiv, p, fdr
  )
) |>
  mutate(
    section = factor(section, COLUMN_BLOCKS),
    column = factor(column, unique(c(CONTRAST_SHORT, TRAIT_SHORT))),
    module = factor(module, rev(modules$modules)),
    tier = case_when(fdr <= ALPHA ~ SIG_LABEL, p <= ALPHA ~ paste("p ≤", ALPHA))
  )

plot <- ggplot(cells, aes(column, module)) +
  geom_tile(aes(fill = r_equiv), colour = "white", linewidth = 0.3) +
  geom_tile(
    aes(linetype = tier), filter(cells, !is.na(tier)),
    fill = NA, colour = "grey10", linewidth = 0.4, width = 0.92, height = 0.88
  ) +
  geom_text(
    aes(label = drop_zero(r_equiv), colour = I(if_else(abs(r_equiv) > 0.75, "white", "grey15"))),
    size = text_mm("dense")
  ) +
  ggh4x::facet_grid2(~section,
    scales = "free_x", space = "free_x",
    strip = block_strips(block_colour(COLUMN_BLOCKS))
  ) +
  scale_fill_change(1, "r-equivalent") +
  scale_linetype_manual(
    values = set_names(c("solid", "22"), c(SIG_LABEL, paste("p ≤", ALPHA))),
    na.translate = FALSE, name = NULL
  ) +
  scale_y_discrete(labels = labels) +
  labs(
    x = NULL, y = NULL, title = "Modules Against PAS and the Phenotypes",
    subtitle = "r-equivalent t / √(t² + df) of each eigengene's least-squares t"
  ) +
  theme_figure() +
  theme(
    panel.grid.major = element_blank(),
    axis.text.x = element_text(
      angle = 90, hjust = 1, vjust = 0.5, face = "bold", colour = "black"
    ),
    strip.text = element_text(size = type_pt("dense")), panel.spacing = unit(1, "mm")
  )

list(
  plot = plot,
  data = mutate(cells, across(c(module, section, column), as.character), label = labels[module])
)
