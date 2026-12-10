# Supplementary Figure 4: every leading-edge protein of every Figure 1 panel A row, at the group
# level, one A4 page per Figure 1A block. One strip per pathway with its NES, FDR and mouse-level
# singscore p at the contrast that chose it; one box per leading-edge protein (the genes that
# carry the set's fgsea enrichment score), ordered by log2 fold change at that contrast and
# wrapped PER_LINE to a line. Each box is split, female left and male right, and filled by the
# log2 fold change, PAS against VEH, in that sex. Thick edge, protein p <= 0.05 in that sex; dot,
# FDR <= 0.1. Supplementary Table 1's leading_edges sheet lists the same proteins.
source(here::here("00_Setup", "Shared_functions", "figures.R"))

inputs <- c(
  enrichment = output_path("02_Statistics", "03_Enrichment", "enrichment.rds"),
  fit = output_path("02_Statistics", "01_Fit", "fit.rds"),
  composition = output_path("02_Statistics", "02_Composition", "composition.rds"),
  proteins = output_path("01_Processing", "02_Quantification", "proteins.rds")
)
enr <- readRDS(inputs[["enrichment"]])
fit <- readRDS(inputs[["fit"]])
sets <- contrast_rows(enr)
data <- heatmap_data(
  fit, readRDS(inputs[["composition"]])$pellet,
  readRDS(inputs[["proteins"]])$proteins$other$n.observations, enr$protein_fibre_r
)
PER_LINE <- 12
LINE_MM <- 6.6
CLIP <- 1.5
sex_of <- set_names(c("female", "male"), SEX_CONTRASTS)
by_sex <- fit$protein_contrasts |>
  filter(contrast %in% SEX_CONTRASTS) |>
  transmute(universe, feature, sex = sex_of[contrast], logFC, P.Value, adj.P.Val)
boxes <- leading_edge_proteins(sets, data$stats) |>
  arrange(match(term, sets$term), effect) |>
  mutate(place = row_number() - 1L, proteins = n(), .by = term) |>
  inner_join(by_sex, by = c("universe", "feature"), relationship = "many-to-many") |>
  left_join(select(sets, term, block, label, NES, padj, score_p), by = "term") |>
  mutate(
    strip = sprintf(
      paste0(
        "**%s**<br><span style='color:#666666'>NES %s, FDR %s<br>",
        "mouse-level p %s; %d proteins</span>"
      ),
      str_replace_all(str_wrap(label, 28), "\n", "<br>"), minus_sign(sprintf("%.2f", NES)),
      signif(padj, 1), signif(score_p, 1), proteins
    ),
    strip = factor(strip, unique(strip)),
    x = place %% PER_LINE + if_else(sex == "female", -0.235, 0.235), y = -(place %/% PER_LINE)
  )
page_of <- function(b) {
  on_page <- filter(boxes, block == b)
  ggplot(on_page, aes(x, y)) +
    geom_tile(aes(fill = logFC), width = 0.47, height = 0.5, colour = "grey75", linewidth = 0.15) +
    geom_tile(
      data = filter(on_page, P.Value <= ALPHA), width = 0.47, height = 0.5,
      fill = NA, colour = "black", linewidth = 0.4
    ) +
    geom_point(data = filter(on_page, adj.P.Val <= FDR_LOOSE), size = 0.6) +
    geom_text(
      aes(x = place %% PER_LINE, label = gene), distinct(on_page, strip, place, y, gene),
      size = text_mm("dense") * 0.9, fontface = "italic", nudge_y = 0.42
    ) +
    facet_grid(strip ~ ., scales = "free_y", space = "free_y", switch = "y") +
    scale_fill_change(CLIP, "log2 FC, PAS vs VEH") +
    scale_x_continuous(limits = c(-0.5, PER_LINE - 0.5), expand = c(0, 0)) +
    scale_y_continuous(expand = expansion(add = c(0.4, 0.65))) +
    labs(
      x = NULL, y = NULL, title = sprintf("Leading-Edge Proteins, %s Rows of Figure 1A", b),
      subtitle = sprintf(
        "each box one protein: female left, male right; thick edge: p ≤ %s; dot: FDR ≤ %s",
        ALPHA, FDR_LOOSE
      )
    ) +
    theme_figure() +
    theme(
      panel.grid = element_blank(), axis.text = element_blank(), axis.ticks = element_blank(),
      strip.placement = "outside", strip.background = element_blank(),
      strip.text.y.left = ggtext::element_markdown(
        angle = 0, hjust = 1, size = pt("dense"), lineheight = 1.1
      ),
      panel.border = element_rect(colour = "grey85", fill = NA, linewidth = 0.2),
      panel.spacing = unit(0.5, "mm"), legend.position = "bottom"
    )
}
blocks <- levels(droplevels(boxes$block))
lines <- boxes |>
  distinct(block, term, proteins) |>
  summarise(lines = sum(ceiling(proteins / PER_LINE)), sets = n(), .by = block)

list(
  plot = map(blocks, page_of),
  height_mm = max(lines$lines * LINE_MM + lines$sets * 2 + 24),
  rows = nrow(sets),
  clip = CLIP,
  proteins = nrow(distinct(boxes, term, feature))
)
