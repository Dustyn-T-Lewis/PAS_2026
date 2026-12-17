# What Figure 1 and its supplement share: which pathway sets each panel lists (contrast_rows(),
# trait_rows(), list_once()), the grid that draws them in every contrast and trait
# (contrast_trait_grid()), the count bars under it and the fibre-r column beside it. Sources
# figures.R, so a panel sources this file alone.
source(here::here("00_Setup", "Shared_functions", "figures.R"))

# Keys as one row under a figure: each key's title to its left, its items in a row.
theme_key <- function() {
  theme(
    legend.position = "bottom", legend.direction = "horizontal",
    legend.box = "horizontal", legend.title.position = "left",
    legend.key.height = unit(2.6, "mm"), legend.key.width = unit(3.5, "mm"),
    legend.spacing.x = unit(4, "mm"), legend.title = element_text(vjust = 1),
    legend.key.spacing.x = unit(1.5, "mm")
  )
}

# Each set once per figure: block by block in factor order, the first n candidates (already in
# display order) that no earlier block lists and that 03_Enrichment did not fold into a stronger
# set (folded_into), so two databases' names for the same proteins take one row.
list_once <- function(candidates, n) {
  reduce(levels(candidates$block), \(listed, b) {
    new <- candidates |>
      filter(block == b, folded_into == term, !term %in% listed$term) |>
      distinct(term, .keep_all = TRUE)
    bind_rows(listed, slice_head(new, n = n))
  }, .init = candidates[0, ])
}

# Figure 1 panel A's rows. A contrast shows its fgsea sets at FDR <= 0.05 that collapsePathways
# keeps (03_Enrichment). Each contrast block lists, HRvLR's way, the five shown full-proteome sets
# with the smallest FDR (then p) in each direction, a set listed once, sorted by NES. The last
# block lists the six MitoCarta sets with the smallest p in a contrast that shows them, grouped by
# that contrast. Each row carries the test that chose it (with its leading edge and set size), the
# mouse-level p of its singscore there and its fibre r.
contrast_rows <- function(enrichment) {
  shown <- filter(enrichment$results, shown, contrast %in% COMPARISON_CONTRASTS)
  full <- shown |>
    filter(universe == "full") |>
    arrange(match(contrast, COMPARISON_CONTRASTS), desc(direction), padj, p) |>
    mutate(block = paste(contrast, direction), block = factor(block, unique(block))) |>
    list_once(5) |>
    mutate(block = CONTRAST_NAMES[contrast])
  mito <- shown |>
    filter(universe == "mito") |>
    slice_min(p, n = 1, by = term, with_ties = FALSE) |>
    slice_min(p, n = 6, with_ties = FALSE) |>
    mutate(block = "MitoCarta")
  fibre <- enrichment$fibre_r |>
    filter(test == "contrast") |>
    select(term, contrast, universe, r, p_fibre = p)
  rows <- bind_rows(full, mito) |>
    mutate(block = factor(block, c(CONTRAST_NAMES, "MitoCarta"))) |>
    # The MitoCarta sets each contrast chose sit together, so one box marks them.
    arrange(
      block, if_else(block == "MitoCarta", match(contrast, COMPARISON_CONTRASTS), 0L), desc(NES)
    ) |>
    select(block, term, collection, contrast, universe, NES, padj, size, leading_edge, score_p) |>
    left_join(fibre, by = c("term", "contrast", "universe")) |>
    mutate(
      key = contrast, code = unname(CONTRAST_NAMES[contrast]), fibre_r = r,
      label = short_name(term), row = set_label(term), shade = row_shade(block),
      tone = block_colour(block)
    )
  mutate(rows, row = factor(row, rev(row)))
}

# Figure 1 panel B's rows: the sets each trait
# shows in either sex (fgsea on the association t, FDR <= 0.05, kept by collapsePathways), per
# trait the each_way with the smallest FDR (then p) that rise with the trait and the each_way that
# fall, sorted by NES; sets in skip and sets listed earlier are passed over. Each row carries the
# test that chose it (its sex, leading edge and set size), the mouse-level p of its singscore
# there and its fibre r.
TRAIT_ROWS <- 3
trait_rows <- function(enrichment, each_way = TRAIT_ROWS, skip = character()) {
  assoc <- enrichment$association_fgsea |>
    mutate(
      trait = factor(TRAIT_SHORT[phenotype], TRAIT_SHORT),
      direction = if_else(NES > 0, "up", "down")
    )
  rows <- assoc |>
    filter(shown, !term %in% skip) |>
    arrange(trait, desc(direction), fgsea_fdr, fgsea_p) |>
    mutate(block = factor(paste(trait, direction), unique(paste(trait, direction)))) |>
    list_once(each_way) |>
    arrange(trait, desc(NES)) |>
    transmute(
      block = trait, term, collection, sex, phenotype, universe, NES, padj = fgsea_fdr, size,
      leading_edge, score_p, key = paste(sex, phenotype),
      code = paste(TRAIT_SHORT[phenotype], names(SEX_NAMES)[match(sex, SEX_NAMES)])
    ) |>
    left_join(
      enrichment$fibre_r |>
        filter(test == "phenotype") |>
        select(term, sex, phenotype, universe, r, p_fibre = p),
      by = c("term", "sex", "phenotype", "universe")
    ) |>
    mutate(
      fibre_r = r, label = short_name(term), row = set_label(term), shade = row_shade(block),
      tone = block_colour(block)
    )
  mutate(rows, row = factor(row, rev(row)))
}

# The contrast and trait grid of Figure 1 for rows: every row in every column of the column blocks
# asked for (the fgsea result in each contrast, then the association fgsea at each trait in females
# and in males), its NES and BH FDR, ringed at FDR <= 0.05 and boxed in the column that chose it.
contrast_trait_grid <- function(enrichment, rows, title, subtitle, blocks = COLUMN_BLOCKS, ...) {
  contrasts <- enrichment$results |>
    filter(term %in% rows$term) |>
    transmute(
      column_block = "Contrast", column = contrast, label = CONTRAST_NAMES[contrast], contrast,
      term, collection, universe, NES, p, fdr = padj, shown
    )
  traits <- enrichment$association_fgsea |>
    filter(term %in% rows$term) |>
    transmute(
      column_block = TRAIT_BLOCKS[sex],
      column = paste(sex, phenotype), label = TRAIT_SHORT[phenotype], sex, phenotype, term,
      collection, universe, NES, p = fgsea_p, fdr = fgsea_fdr, shown
    )
  cells <- bind_rows(contrasts, traits) |>
    arrange(
      factor(column_block, COLUMN_BLOCKS), match(contrast, COMPARISON_CONTRASTS),
      match(phenotype, names(TRAIT_SHORT))
    ) |>
    relocate(sex, phenotype, .after = contrast) |>
    filter(column_block %in% blocks) |>
    inner_join(select(rows, term, row, block, shade), by = "term") |>
    arrange(block, match(term, rows$term))
  columns <- distinct(cells, column, column_block, label)
  columns <- grid_columns(set_names(columns$column, columns$label), columns$column_block)
  grid <- dot_grid(
    transmute(cells,
      column = factor(column, columns$key), column_block = factor(column_block, blocks),
      row, block, shade, value = NES, p = fdr, sig = fdr <= ALPHA
    ),
    columns, title, subtitle, "NES", 3, "FDR",
    chosen = filter(distinct(rows, block, key, row), key %in% columns$key), ...
  )
  list(grid = grid, cells = cells, columns = columns)
}

# The count bars under a contrast or trait grid of Figure 1: the distinct sets at FDR <= ALPHA in
# each of the grid's columns, rising above zero and falling below, stacked by database, with the
# totals printed. Every column keeps its place, empty or not, and the y range is that of every
# column of counts, so the two panels' bars share one scale.
column_count_bars <- function(counts, columns) {
  bars <- counts |>
    filter(distinct_fdr_le_0.05 > 0) |>
    mutate(up = direction == "up", value = if_else(up, 1L, -1L) * distinct_fdr_le_0.05)
  drawn <- bars |>
    semi_join(columns, by = c(column = "key")) |>
    transmute(
      column = factor(column, columns$key),
      column_block = factor(column_block, levels(columns$column_block)), up,
      database = factor(collection, names(DATABASE_COLOURS)), value
    )
  totals <- columns |>
    select(column, column_block) |>
    expand_grid(up = c(TRUE, FALSE)) |>
    left_join(summarise(drawn, value = sum(value), .by = c(column, up)), by = c("column", "up")) |>
    mutate(value = coalesce(value, 0L))
  ggplot(drawn, aes(column, value)) +
    geom_blank(data = totals) +
    geom_col(aes(fill = database), width = 0.5) +
    geom_hline(yintercept = 0, linewidth = 0.3) +
    geom_text(
      data = totals, aes(label = abs(value), vjust = if_else(up, -0.35, 1.35)),
      size = text_mm("dense"), fontface = "bold"
    ) +
    ggh4x::facet_grid2(. ~ column_block, scales = "free_x", space = "free_x") +
    scale_x_discrete(labels = set_names(as.character(columns$label), columns$key)) +
    scale_y_continuous(
      labels = abs, breaks = scales::breaks_pretty(4), expand = expansion(mult = 0.24),
      limits = range(0, summarise(bars, value = sum(value), .by = c(column, up))$value)
    ) +
    scale_fill_manual(values = DATABASE_COLOURS, name = "Database") +
    labs(x = NULL, y = sprintf("Sets, FDR ≤ %s<br>down · up", ALPHA)) +
    theme_figure() +
    theme_key() +
    theme(
      strip.text = element_blank(), panel.grid.major.x = element_blank(),
      panel.spacing = unit(0.8, "mm"), axis.ticks.x = element_blank(),
      axis.text.x = element_text(
        face = "bold", colour = "black", angle = 90, hjust = 1, vjust = 0.5
      ),
      axis.title.y = ggtext::element_markdown(size = type_pt("dense"), lineheight = 1.1),
      plot.margin = margin(0, 1.5, 1.5, 1.5)
    )
}

# One column beside a dot grid, in its row blocks: each row's fibre r (03_Enrichment's fibre_r, the
# within-group r of its leading-edge mean with the contractile fibre score), printed on a tile
# shaded by |r|. rows holds row, block and fibre_r.
fibre_column <- function(rows, header = "Fibre r") {
  ggplot(mutate(rows, header = header), aes(header, row)) +
    geom_tile(aes(fill = abs(fibre_r)), width = 1, height = 0.88) +
    geom_text(
      aes(
        label = minus_sign(drop_zero(fibre_r, "%+.2f")),
        colour = I(if_else(abs(fibre_r) > 0.6, "white", "grey10"))
      ),
      size = text_mm("dense")
    ) +
    ggh4x::facet_grid2(block ~ header,
      scales = "free", space = "free", strip = block_strips(block_colour(header))
    ) +
    scale_fill_gradient(low = "grey97", high = "grey25", limits = c(0, 1), guide = "none") +
    labs(x = NULL, y = NULL) +
    theme_figure() +
    theme(
      panel.grid = element_blank(), strip.placement = "outside", strip.text.y = element_blank(),
      axis.text = element_blank(), axis.ticks = element_blank(),
      panel.spacing = unit(0.8, "mm"), plot.margin = margin(1.5, 0, 0, 1.5)
    )
}

# Figure 1 panel A or B: the grid of rows in every column of blocks, with the count bars under it,
# and the panel's tables; chosen names the columns that say which test chose each row.
pathway_panel <- function(enrichment, rows, title, subtitle, blocks, chosen) {
  drawn <- contrast_trait_grid(enrichment, rows, title, subtitle, blocks = blocks)
  counts <- enrichment$set_counts |>
    mutate(
      column_block = if_else(is.na(contrast), TRAIT_BLOCKS[sex], "Contrast"),
      column = coalesce(contrast, paste(sex, phenotype)),
      label = coalesce(CONTRAST_NAMES[contrast], TRAIT_SHORT[phenotype]),
      .before = 1
    )
  list(
    plot = list(
      grid = drawn$grid + theme_key() + theme(
        axis.text.x = element_blank(), plot.margin = margin(1.5, 0, 0, 1.5)
      ),
      bars = column_count_bars(counts, drawn$columns)
    ),
    data = list(
      rows = rows |>
        mutate(block = as.character(block)) |>
        select(
          block,
          set = term, collection, label, all_of(chosen), universe, NES, fdr = padj,
          score_p, fibre_r, fibre_p = p_fibre
        ),
      cells = drawn$cells |>
        mutate(
          block = as.character(block),
          selected = paste(term, column) %in% paste(rows$term, rows$key)
        ) |>
        select(
          block,
          set = term, collection, universe, all_of(unname(chosen)), NES, fdr, shown,
          selected
        ),
      counts = semi_join(counts, drawn$columns, by = c(column = "key"))
    ),
    rows = nrow(rows)
  )
}
