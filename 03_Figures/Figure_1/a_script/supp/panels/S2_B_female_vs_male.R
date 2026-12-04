# Supplementary Figure 2 B: each full-proteome protein's PAS effect in females against males
# (01_Fit), coloured by the sex in which Π <= 0.05, with Pearson and Spearman correlations over all
# proteins; proteins at Π <= 0.05 in both sexes are named, their labels kept off every point. The
# sheet holds the proteins at Π <= 0.05 in either sex.
source(here::here("00_Setup", "Shared_functions", "figures.R"))

inputs <- c(fit = output_path("02_Statistics", "01_Fit", "fit.rds"))
both <- readRDS(inputs[["fit"]])$protein_contrasts |>
  filter(universe == "full", contrast %in% SEX_CONTRASTS) |>
  select(feature, gene, contrast, logFC, pi_score) |>
  pivot_wider(names_from = contrast, values_from = c(logFC, pi_score)) |>
  rename_with(\(x) str_replace(x, "PAS_vs_VEH_", ""))
PANEL_MM <- 80
CLASS_COLOURS <- c(
  `Female only` = "#D55E00", `Male only` = "#0072B2", Both = "black", Neither = "grey80"
)
both <- both |>
  mutate(
    class = case_when(
      pi_score_female <= ALPHA & pi_score_male <= ALPHA ~ "Both",
      pi_score_female <= ALPHA ~ "Female only", pi_score_male <= ALPHA ~ "Male only",
      .default = "Neither"
    )
  ) |>
  arrange(class != "Neither", class == "Both")
pearson <- cor.test(both$logFC_female, both$logFC_male)
spearman <- cor.test(both$logFC_female, both$logFC_male, method = "spearman", exact = FALSE)
label <- sprintf(
  "Pearson r = %.2f (%.2f to %.2f)\nSpearman ρ = %.2f, %s", pearson$estimate,
  pearson$conf.int[1], pearson$conf.int[2], spearman$estimate, format_p(spearman$p.value)
)
class_counts <- count(both, class)
reach <- max(abs(c(both$logFC_female, both$logFC_male)))

plot <- ggplot(both, aes(logFC_female, logFC_male)) +
  geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey50") +
  geom_vline(xintercept = 0, linewidth = 0.25, colour = "grey50") +
  geom_abline(linetype = "22", linewidth = 0.3, colour = "grey40") +
  geom_point(aes(colour = class), size = 0.7, stroke = 0) +
  # Every protein joins the layer unlabelled, so the names keep clear of the points.
  ggrepel::geom_text_repel(
    aes(label = if_else(class == "Both", gene, "")),
    size = TEXT_MM, fontface = "italic", segment.size = 0.2, min.segment.length = 0,
    max.overlaps = Inf, box.padding = 0.5, point.padding = 0.1, point.size = 0.7,
    force = 3, seed = SEED
  ) +
  annotate("text",
    x = -reach, y = reach, label = label, hjust = 0, vjust = 1, size = TEXT_MM,
    lineheight = 0.95
  ) +
  scale_colour_manual(
    values = CLASS_COLOURS, breaks = names(CLASS_COLOURS),
    labels = \(x) sprintf("%s (%d)", x, class_counts$n[match(x, class_counts$class)]),
    name = sprintf("Π ≤ %s in", ALPHA)
  ) +
  coord_cartesian(xlim = c(-reach, reach), ylim = c(-reach, reach)) +
  ggh4x::force_panelsizes(rows = unit(PANEL_MM, "mm"), cols = unit(PANEL_MM, "mm")) +
  guides(colour = guide_legend(override.aes = list(size = 1.5))) +
  labs(
    x = "log2 FC, PAS vs VEH, female", y = "log2 FC, PAS vs VEH, male",
    title = "Female and male responses",
    subtitle = sprintf("%s proteins; dashed: equal change", format(nrow(both), big.mark = ","))
  ) +
  theme_figure() +
  theme(legend.direction = "vertical")

list(plot = plot, data = filter(both, class != "Neither"))
