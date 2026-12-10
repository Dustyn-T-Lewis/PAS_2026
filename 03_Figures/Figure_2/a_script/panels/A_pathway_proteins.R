# Figure 2: the proteins behind the Figure 1 panel A rows that hold at the mouse level (the set's
# singscore differs at the contrast that chose the row, 01_Fit, p <= 0.05), at the group level.
# One row per pathway, one box per leading-edge protein (up to eight, those with the largest
# absolute log2 fold change at that contrast), each box split female left and male right and
# filled by the log2 fold change, PAS against VEH, in that sex. Thick edge, protein p <= 0.05 in
# that sex; dot, FDR <= 0.1. Supplementary Figure 4 draws the same proteins mouse by mouse.
# Figure_2.R flags the proteins drawn in Supplementary Table 2.
source(here::here("00_Setup", "Shared_functions", "figures.R"))

inputs <- c(
  enrichment = output_path("02_Statistics", "03_Enrichment", "enrichment.rds"),
  fit = output_path("02_Statistics", "01_Fit", "fit.rds"),
  composition = output_path("02_Statistics", "02_Composition", "composition.rds"),
  proteins = output_path("01_Processing", "02_Quantification", "proteins.rds")
)
enr <- readRDS(inputs[["enrichment"]])
fit <- readRDS(inputs[["fit"]])
sets <- confirmed_rows(contrast_rows(enr))
data <- heatmap_data(
  fit, readRDS(inputs[["composition"]])$pellet,
  readRDS(inputs[["proteins"]])$proteins$other$n.observations, enr$protein_fibre_r
)
ROW_MM <- 9
WIDTH_MM <- 200
sex_of <- set_names(c("female", "male"), SEX_CONTRASTS)
by_sex <- fit$protein_contrasts |>
  filter(contrast %in% SEX_CONTRASTS) |>
  transmute(universe, feature, sex = sex_of[contrast], logFC, P.Value, adj.P.Val)
proteins <- leading_edge_proteins(sets, data$stats)
boxes <- proteins |>
  arrange(match(term, sets$term), effect) |>
  mutate(place = row_number() - 1L, .by = term) |>
  inner_join(by_sex, by = c("universe", "feature"), relationship = "many-to-many") |>
  left_join(select(sets, term, block, label, NES, padj), by = "term") |>
  mutate(
    row = sprintf(
      "**%s**<br><span style='color:#666666'>NES %s, FDR %s</span>",
      str_replace_all(str_wrap(label, 30), "\n", "<br>"), minus_sign(sprintf("%.2f", NES)),
      signif(padj, 1)
    ),
    row = factor(row, rev(unique(row))), block = droplevels(block),
    x = place + if_else(sex == "female", -0.235, 0.235)
  )
plot <- ggplot(boxes, aes(x, row)) +
  geom_tile(aes(fill = logFC), width = 0.47, height = 0.5, colour = "grey75", linewidth = 0.15) +
  geom_tile(
    data = filter(boxes, P.Value <= ALPHA), width = 0.47, height = 0.5,
    fill = NA, colour = "black", linewidth = 0.45
  ) +
  geom_point(data = filter(boxes, adj.P.Val <= FDR_LOOSE), size = 0.7) +
  geom_text(
    aes(x = place, label = gene), distinct(boxes, block, row, place, gene),
    size = text_mm("dense"), fontface = "italic", nudge_y = 0.4
  ) +
  ggh4x::facet_grid2(
    block ~ .,
    scales = "free_y", space = "free_y", switch = "y",
    strip = block_strips(y = strong(levels(boxes$block)))
  ) +
  scale_fill_change(LE_CLIP, "log2 FC, PAS vs VEH") +
  scale_x_continuous(expand = expansion(add = 0.1)) +
  scale_y_discrete(expand = expansion(add = c(0.45, 0.65))) +
  labs(
    x = NULL, y = NULL, title = "Proteins Behind the Pathway Calls",
    subtitle = sprintf(
      "each box one protein: female left, male right; thick edge: p ≤ %s; dot: FDR ≤ %s",
      ALPHA, FDR_LOOSE
    )
  ) +
  theme_figure() +
  theme(
    panel.grid = element_blank(), axis.text.x = element_blank(), axis.ticks = element_blank(),
    axis.text.y = ggtext::element_markdown(size = pt("dense"), lineheight = 1.1),
    strip.placement = "outside", legend.position = "bottom", panel.spacing = unit(0.8, "mm")
  )

list(
  plot = plot,
  rows = nrow(sets),
  drawn = transmute(proteins, figure = "Figure 1A", term, feature),
  width_mm = WIDTH_MM,
  height_mm = nrow(sets) * ROW_MM + 24
)
