# Supplementary Figure 2 H: the literature-informed and ROS sets, grouped by the hypothesis that
# named them, with the direction each hypothesis expected; fgsea per contrast, BH across the list
# (03_Enrichment), in the pathway grid with each set's database as a coloured square after its name,
# read from its MSigDB or MitoCarta prefix.
source(here::here("00_Setup", "Shared_functions", "figures.R"))

inputs <- c(enrichment = output_path("02_Statistics", "03_Enrichment", "enrichment.rds"))
literature <- readRDS(inputs[["enrichment"]])$literature
PREFIX_DATABASE <- c(
  GOBP = "GO:BP", HALLMARK = "Hallmark", MITOCARTA = "MitoCarta", REACTOME = "Reactome"
)
# Neighbouring blocks banded in alternating greys; the one-set block's row taller, so its
# two-line strip fits.
SHADES <- scales::alpha(c("grey94", "grey86"), 0.5)
MIN_BLOCK_MM <- 10
# The direction each hypothesis expected, after the set's name; none stated: no glyph.
EXPECTED <- c(up = " ↑", down = " ↓", unclear = "")

rows <- literature |>
  filter(contrast == SEX_CONTRASTS[["female"]]) |>
  mutate(
    block = hypothesis |>
      str_replace("named in advance", "prespecified") |>
      str_wrap(12) |>
      factor()
  ) |>
  arrange(block) |>
  transmute(
    block,
    term = set, collection = unname(PREFIX_DATABASE[str_extract(set, "^[A-Z]+")]),
    label = paste0(set_label(set, 52), EXPECTED[expected]),
    shade = SHADES[2 - as.integer(block) %% 2]
  )

grid <- pathway_grid(
  transmute(literature,
    term = set, column = contrast, value = NES, p = list_fdr, sig = list_fdr <= ALPHA
  ),
  rows,
  tibble(
    column = COMPARISON_CONTRASTS, column_block = "Contrast",
    label = CONTRAST_SHORT[COMPARISON_CONTRASTS]
  ),
  title = "Literature-informed and ROS sets",
  subtitle = "By hypothesis; arrow: the direction it expected; ring: FDR ≤ 0.05",
  tones = set_names(c("Contrast", levels(rows$block))), min_block_mm = MIN_BLOCK_MM,
  column_mm = 10, row_mm = 9.2
) +
  theme(strip.text.y.left = element_text(
    angle = 0, hjust = 0, size = 5.5, margin = margin(1.5, 1.5, 1.5, 1.5)
  ))

list(
  plot = grid,
  data = literature |>
    left_join(select(rows, set = term, label, collection), by = "set") |>
    transmute(hypothesis, expected, set, label, collection, contrast, NES, fdr = list_fdr)
)
