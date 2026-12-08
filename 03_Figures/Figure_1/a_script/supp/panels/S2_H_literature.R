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
# The direction each hypothesis expected, after the set's name; none stated: no glyph.
EXPECTED <- c(up = " ↑", down = " ↓", unclear = "")

rows <- literature |>
  filter(contrast == SEX_CONTRASTS[["female"]]) |>
  mutate(
    block = hypothesis |>
      str_replace("named in advance", "prespecified") |>
      # One row cannot hold a two-line strip.
      str_replace("Pipecolate handling", "Pipecolate") |>
      str_wrap(12) |>
      factor()
  ) |>
  arrange(block) |>
  transmute(
    block,
    term = set, collection = unname(PREFIX_DATABASE[str_extract(set, "^[A-Z]+")]),
    label = paste0(short_name(set), EXPECTED[expected]),
    row = paste0(set_label(set), EXPECTED[expected]),
    shade = row_shade(block)
  ) |>
  mutate(row = factor(row, rev(row)))
columns <- grid_columns(set_names(COMPARISON_CONTRASTS, CONTRAST_SHORT), "Contrast")

grid <- dot_grid(
  literature |>
    inner_join(select(rows, set = term, row, block, shade), by = "set") |>
    transmute(
      column = factor(contrast, columns$key), column_block = factor("Contrast"), row, block,
      shade, value = NES, p = list_fdr, sig = list_fdr <= ALPHA
    ),
  columns, "Literature-Informed and ROS Sets",
  paste0(
    "By hypothesis; arrow: the direction it expected; ring: ", SIG_LABEL, "<br>",
    database_key(intersect(names(DATABASE_COLOURS), rows$collection))
  ),
  "NES", 3, "FDR",
  # The hypotheses' names read across, in grey boxes.
  strip = ggh4x::strip_themed(
    background_x = ggh4x::elem_list_rect(
      fill = light(strong("Contrast")), colour = strong("Contrast"), linewidth = 0.3
    ),
    text_x = ggh4x::elem_list_text(face = "bold", colour = strong("Contrast")),
    background_y = ggh4x::elem_list_rect(
      fill = light("grey45"), colour = "grey45", linewidth = 0.3
    ),
    text_y = ggh4x::elem_list_text(
      face = "bold", colour = "grey45", angle = 0, hjust = 0, size = pt("dense")
    )
  )
)

list(
  plot = grid,
  data = literature |>
    left_join(select(rows, set = term, label, collection), by = "set") |>
    transmute(hypothesis, expected, set, label, collection, contrast, NES, fdr = list_fdr)
)
