# Figure style, after HRvLR's: colours sampled from the design panel so a contrast looks the same
# in the schematic and every plot, a minimal theme, the plots more than one panel draws, and the
# writers every figure script uses. Every figure and panel script sources this file, which sources
# helpers.R; a composite that writes a table also sources tables.R.

source(here::here("00_Setup", "Shared_functions", "helpers.R"))
library(ggplot2)
library(patchwork)

SEX_COLOURS <- c(Female = "#D55E00", Male = "#0072B2")
# Every figure names groups, contrasts and traits by these codes; Supplementary Figure 1E spells
# them out.
GROUP_LABELS <- c(VEH_F = "F VEH", PAS_F = "F PAS", VEH_M = "M VEH", PAS_M = "M PAS")
# Up and down in green and magenta (PiYG), so direction never borrows a group's orange or blue;
# fold changes, NES, correlations and r-equivalents all use it.
DIRECTION_COLOURS <- c(Down = "#C51B7D", Up = "#4D9221")
TRAIT_SHORT <- c(
  csa_mean = "CSA", capillary_density = "Capillaries", satellite_cells_per_fiber = "Sat. cells",
  conductance_sol_pyr = "Sol. pyr", conductance_pla_pyr = "Pla. pyr",
  conductance_sol_oct = "Sol. oct"
)
# Units as 00_Setup/Input's dictionary gives them (CSA assumed; capillary density undefined).
TRAIT_UNITS <- c(
  csa_mean = "µm²", capillary_density = "as recorded", satellite_cells_per_fiber = "per fibre",
  conductance_sol_pyr = "JO2 per ΔG_ATP", conductance_pla_pyr = "JO2 per ΔG_ATP",
  conductance_sol_oct = "JO2 per ΔG_ATP"
)
CONTRAST_SHORT <- c(PAS_vs_VEH_female = "F", PAS_vs_VEH_male = "M", treatment_by_sex = "T×S")
# Each contrast in three tones, as the design panel draws it: line for marks and box borders, fill
# for the box tint, ink for text on white.
CONTRAST_PALETTE <- tibble::tribble(
  ~contrast, ~line, ~fill, ~ink,
  "PAS_vs_VEH_female", "#D55E00", "#FBDCC8", "#A34400",
  "PAS_vs_VEH_male", "#0072B2", "#CCE3F0", "#005282",
  "treatment_by_sex", "#7B3294", "#E8D5EE", "#5A2370",
  "sex_in_VEH", "#737373", "#E5E5E5", "#525252",
  "sex_in_PAS", "#A6A6A6", "#F0F0F0", "#737373"
)
contrast_tone <- \(tone) set_names(CONTRAST_PALETTE[[tone]], CONTRAST_PALETTE$contrast)
# Paul Tol's muted and medium-contrast tones, away from the up and down magenta and green and the
# female orange and male blue, so a database never reads as a direction or a sex.
DATABASE_COLOURS <- c(
  "GO:BP" = "#44AA99", Reactome = "#332288", Hallmark = "#DDCC77", KEGG = "#88CCEE",
  MitoCarta = "#997700"
)
# 05_Sensitivity's one variant named by a sample ID, as the reader should see it.
variant_label <- \(x) str_replace(x, "without PAS_M1", "without M PAS mouse 1")
# Models A (the main model), B and C of 05_Sensitivity.
MODEL_NAMES <- c(
  A = "A: groups + sv1", B = "B: groups + run depth + MitoCarta + contractile",
  C = "C: groups + sv1 + MitoCarta + contractile"
)
# Greys, so no model reads as a sex.
MODEL_COLOURS <- c(A = "grey20", B = "grey55", C = "grey82")
# Dot area stops growing at this -log10 FDR or p; NES colours stop at NES_LIMIT, so every pathway
# grid reads on one scale. A grid row is GRID_ROW_MM tall and a column GRID_COLUMN_MM wide unless
# a panel needs otherwise, column blocks BLOCK_GAP_MM apart (room for the count bars' axes); a
# set's name wraps at GRID_LABEL_CHARACTERS, and the count bars under a grid are BAR_MM tall.
LOG_CAP <- 4
NES_LIMIT <- 2.5
GRID_ROW_MM <- 3.8
GRID_COLUMN_MM <- 6
BLOCK_GAP_MM <- 4.5
GRID_LABEL_CHARACTERS <- 40
BAR_MM <- 17
# The smallest text any figure prints, 5.5 pt, in geom_text() mm.
TEXT_MM <- 5.5 / .pt

# Printed sizes: main figures 180 mm wide and at most 235 mm tall; supplements fill A4 portrait
# pages inside PAGE_MARGIN_MM, the caption under the figure in CAPTION_PT type.
FIGURE_WIDTH_MM <- 180
FIGURE_MAX_MM <- 235
A4_MM <- c(width = 210, height = 297)
PAGE_MARGIN_MM <- 12
CAPTION_PT <- 7

# Two shaded columns beside each row of Figures 1 and 2, between its database square and the grid:
# its fibre r (03_Enrichment's fibre_r, the within-group r of its leading-edge mean with the
# contractile fibre score), shaded by |r| from white to dark grey, and the larger of its fgsea
# FDRs under models B and C (05_Sensitivity), drawn as the grid's dots. Figure 3 keeps the Figure
# 1 rows with absolute fibre r < FIBRE_R that stay at FDR <= ALPHA under both models.
FIBRE_R <- 0.5
FIBRE_RAMP <- c("grey97", "grey25")
fibre_shade <- \(r) scales::colour_ramp(FIBRE_RAMP)(pmin(abs(r), 1))
# r with its sign and two decimals, the leading zero dropped so it fits the column.
fibre_label <- \(r) {
  str_replace(sprintf("%+.2f", r), "^([+-])0\\.", "\\1.") |>
    str_replace("^-", "−")
}
SIDE_COLUMN_MM <- 5.2
# Centres, in mm left of the grid's first column block: the FDR column, the fibre column and the
# database square.
SIDE_MM <- c(models = 3.2, fibre = 8.8, square = 13.3)
FIBRE_NOTE <- paste0(
  "Fibre r: Pearson r between the set's leading-edge mean (proteins z-scored) and the GO:CC ",
  "contractile muscle fibre score, group means removed from both; shade, absolute r."
)

# HRvLR's figure theme: minimal, a light major grid, a bold title over a bold italic grey subtitle,
# and the lowercase panel letter in a left margin column level with the title. Keys sit under the
# plot, small, so panels in a row share their plot area once aligned.
theme_figure <- function() {
  theme_minimal(base_size = 7, base_family = "Helvetica") +
    theme(
      plot.title = element_text(face = "bold", size = 8.5, margin = margin(b = 0.5)),
      plot.subtitle = element_text(
        face = "bold.italic", size = 6.5, colour = "grey40", lineheight = 1.1,
        margin = margin(b = 3)
      ),
      plot.title.position = "plot",
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(linewidth = 0.2),
      strip.text = element_text(face = "bold"),
      legend.position = "bottom",
      legend.key.size = unit(2.5, "mm"),
      legend.text = element_text(size = 6, margin = margin(l = 1, r = 4)),
      # Room between a key's title and its labels (a colour bar's end label sits under its edge),
      # and between keys stacked in one box.
      legend.title = element_text(margin = margin(r = 8, b = 4)),
      legend.margin = margin(0), legend.box.spacing = unit(1.5, "mm"),
      legend.spacing.y = unit(2.5, "mm"),
      plot.tag = element_text(face = "bold", size = 9, vjust = 1, margin = margin(r = 2)),
      plot.tag.location = "margin", plot.tag.position = "left"
    )
}

# The key every continuous fill or colour scale uses.
colour_bar <- \(...) {
  guide_colourbar(
    barwidth = unit(14, "mm"), barheight = unit(2, "mm"),
    theme = theme(legend.text = element_text(margin = margin(t = 1.5))), ...
  )
}

# p as the labels print it, without scientific notation.
format_p <- \(p) if_else(p < 0.001, "p < 0.001", sprintf("p = %.2g", p))

# Names the source writes in capitals or with punctuation that the upper-case MSigDB and CORUM
# names lose, restored after sentence casing: LABEL_UPPER's words in capitals, then LABEL_FIXES
# (regex = replacement).
LABEL_UPPER <- paste0(
  "\\b(Ci|Civ|Ciii|Ii|Iii|Srp|Er|Mhc|Copi|Copii|Mitrac|Pa700|Bbs|Tp53|Gtse1|Cdh1|Cdc20|Ddb2|",
  "Zfand2b|Ampk|Gsk3b|Spop|Tnfr2|Fceri|stat|erad|nmda|ostc)\\b"
)
LABEL_FIXES <- c(
  "\\bCoa3 Hspa9 Timm44 Tim23\\b" = "COA3-HSPA9-TIMM44-TIM23", "\\b[Aa]pc C\\b" = "APC/C",
  "\\bEif2ak4 Gcn2\\b" = "EIF2AK4 (GCN2)", "\\bFe S\\b" = "Fe-S", "\\bG2 M\\b" = "G2/M",
  "\\bNf (kappab|Kb)\\b" = "NF-κB", "\\bMtrna\\b" = "mtRNA", "\\bgolgi\\b" = "Golgi",
  "\\bnmd$" = "(NMD)", "\\bupr$" = "(UPR)", "\\bPD-L1 CD274\\b" = "PD-L1 (CD274)",
  "cycle TCA cycle" = "cycle (TCA cycle)", "^Valine leucine" = "Valine, leucine",
  " (dependent|mediated|based|localized)\\b" = "-\\1", "\\bhcm$" = "(HCM)",
  "^C(I|II|III|IV|V) subunits$" = "Complex \\1 subunits", "\\bHuntingtons\\b" = "Huntington's",
  "control rqc" = "control (RQC)"
)

# Display names for pathway sets: the collection prefix dropped, sentence case as HRvLR's (a
# capitalised word after the first lowered; acronyms, symbols and two-letter words kept, bar a
# few short joining words; LABEL_UPPER and LABEL_FIXES restored) and, when a width is given,
# wrapped at width characters onto at most two lines, the second cut short if it must be.
set_label <- function(term, width = NULL) {
  label <- enrichVolcano::clean_label(term, width = 200) |>
    str_replace_all("(?<=\\s)([A-Z][a-z]{2,}|Of|In|By|To|On|At|As|Or)\\b", tolower) |>
    str_replace_all(LABEL_UPPER, toupper) |>
    str_replace_all(LABEL_FIXES)
  if (is.null(width)) {
    return(label)
  }
  map_chr(str_wrap(label, width), \(x) {
    lines <- str_split_1(x, "\n")
    second <- str_trunc(paste(lines[-1], collapse = " "), width, ellipsis = "…")
    paste(c(lines[1], second[length(lines) > 1]), collapse = "\n")
  })
}

# Facet strips as HRvLR's block_strips(): a light tint inside a thin border in the block's colour,
# the name in bold in its darker tone. Each strip is keyed, in display order, by a contrast,
# "MitoCarta" (its database colour) or "" (no box); any other key is grey.
STRIP_TONES <- tibble::tribble(
  ~key, ~line, ~fill, ~ink,
  "MitoCarta", "#997700", "#EBE4CC", "#7A5F00",
  "other", "#5B6770", "#E6E8EA", "#5B6770"
)
strip_tone <- function(keys, tone) {
  palette <- c(contrast_tone(tone), set_names(STRIP_TONES[[tone]], STRIP_TONES$key))
  unname(coalesce(palette[keys], palette[["other"]]))
}
contrast_strips <- function(x = NULL, y = NULL) {
  boxes <- \(keys) {
    blank <- keys %in% ""
    ggh4x::elem_list_rect(
      fill = if_else(blank, "transparent", strip_tone(keys, "fill")),
      colour = if_else(blank, "transparent", strip_tone(keys, "line")), linewidth = 0.3
    )
  }
  text <- \(keys) ggh4x::elem_list_text(colour = strip_tone(keys, "ink"), face = "bold")
  ggh4x::strip_themed(
    background_x = if (length(x)) boxes(x), text_x = if (length(x)) text(x),
    background_y = if (length(y)) boxes(y), text_y = if (length(y)) text(y)
  )
}

# Mice as points, fill by group and shape by treatment (circle vehicle, triangle PAS), with one
# key that shows both; the data need group (as FIGURE_GROUPS codes). position goes to geom_point().
group_points <- function(position = "identity") {
  list(
    geom_point(aes(fill = group, shape = str_sub(group, 1, 3)),
      position = position, size = 1.5, colour = "grey15", stroke = 0.25
    ),
    scale_fill_manual(
      values = GROUP_COLOURS, labels = GROUP_LABELS, name = NULL,
      guide = guide_legend(
        nrow = 2, byrow = TRUE, order = 1, override.aes = list(shape = c(21, 24, 21, 24))
      )
    ),
    scale_shape_manual(values = c(VEH = 21, PAS = 24), guide = "none")
  )
}
# The group codes as upright x ticks, for group_points() on a group axis.
GROUP_AXIS <- scale_x_discrete(labels = GROUP_LABELS, guide = guide_axis(angle = 90))

# PCA scores with a shaded 95% t-ellipse per group (fill: group; shape: treatment), the PERMANOVA
# terms in the top-right corner (bold at p <= 0.05), and dark grey arrows (x, y, label) from the
# origin, each named near its head, the names repelled off the points. An arrow of length 1 on an
# axis reaches 80% of the largest score.
pca_panel <- function(scores, variance, title, subtitle, permanova, arrows) {
  axis <- \(i) sprintf("PC%d (%.1f%%)", i, 100 * variance[i])
  scores <- mutate(scores, group = factor(group, FIGURE_GROUPS))
  reach <- 0.8 * max(abs(c(scores$PC1, scores$PC2)))
  arrows <- mutate(arrows, x = x * reach, y = y * reach)
  terms <- c(sex = "Sex", treatment = "Treatment", `sex:treatment` = CONTRAST_SHORT[[3]])
  permanova <- permanova |>
    filter(term %in% names(terms)) |>
    transmute(
      text = sprintf("%s  R² %.2f, %s", terms[term], r2, format_p(p)),
      face = if_else(p <= ALPHA, "bold", "plain"),
      vjust = 1.5 + 1.35 * (row_number() - 1)
    )
  ggplot(scores, aes(PC1, PC2)) +
    stat_ellipse(
      aes(fill = group, colour = after_scale(fill)),
      geom = "polygon", type = "t", level = 0.95, linewidth = 0.3, alpha = 0.12,
      show.legend = FALSE
    ) +
    geom_segment(
      aes(0, 0, xend = x, yend = y), arrows,
      arrow = grid::arrow(length = grid::unit(1.1, "mm"), type = "closed"), linewidth = 0.45,
      colour = "grey25"
    ) +
    group_points() +
    # The points and steps along each arrow join the layer unlabelled, so the names keep clear
    # of the points and the arrows.
    ggrepel::geom_text_repel(
      aes(x, y, label = label),
      bind_rows(
        arrows, transmute(scores, x = PC1, y = PC2, label = ""),
        cross_join(select(arrows, x, y), tibble(k = 1:9 / 10)) |>
          transmute(x = x * k, y = y * k, label = "")
      ),
      size = TEXT_MM, fontface = "bold", colour = "grey25", lineheight = 0.9,
      box.padding = unit(1, "mm"), point.size = 2, point.padding = unit(0.5, "mm"),
      min.segment.length = unit(2, "mm"), segment.size = 0.2, segment.colour = "grey50",
      max.overlaps = Inf, seed = SEED
    ) +
    geom_text(
      aes(Inf, Inf, label = text, fontface = face, vjust = vjust), permanova,
      hjust = 1.04, size = TEXT_MM, colour = "grey15", inherit.aes = FALSE
    ) +
    scale_x_continuous(expand = expansion(mult = 0.15)) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.3))) +
    labs(x = axis(1), y = axis(2), title = title, subtitle = subtitle) +
    theme_figure()
}

# HRvLR's keys: one row along the bottom, each key's title to its left.
KEY_THEME <- theme(
  legend.position = "bottom", legend.direction = "horizontal", legend.box = "horizontal",
  legend.title.position = "left", legend.box.just = "center", legend.location = "plot",
  legend.title = element_text(size = 6.5, face = "bold", colour = "grey20", margin = margin(r = 2)),
  legend.text = element_text(size = 6, margin = margin(l = 0.5, r = 1)),
  legend.key.spacing.x = unit(1, "mm"), legend.spacing.x = unit(4, "mm"),
  legend.box.spacing = unit(2, "mm")
)

# The database key of a pathway grid or its count bars: squares in two rows, after the size key.
DATABASE_GUIDE <- guide_legend(order = 2, nrow = 2, override.aes = list(size = 2.6))

# Pathway sets as a dot grid, after HRvLR's dot_grid(): one row per set within its block, one
# column per contrast or trait, each block a thin-framed panel under a tinted strip, a band behind
# each row, a dot per cell (fill value, keyed as fill_name on a PiYG scale to +-fill_limit; area
# -log10 p, keyed as size_name, faint grey edge) and a black ring where sig. rows holds block (a
# factor in display order), term and label, top to bottom, and optionally shade (the band's
# colour, NA for none) and collection (its database, drawn as a coloured square after the label);
# cells holds term, column, value, p (an FDR or a p) and sig; columns holds column, column_block
# and label, in display order. chosen (block, column, term) boxes each row in the column that chose
# it, one box per run of neighbouring rows. side_columns draws rows' fibre_r and, where rows has an
# fdr_bc column, fdr_bc (NA leaves a cell empty) as SIDE_MM columns. tones maps a strip's name to
# its contrast_strips() key. Panels have a fixed size, column_mm a column and row_mm a row, a block
# at least min_block_mm tall so a short block's strip label fits. column_labels = FALSE leaves the
# column names to count_bars() underneath. Dot area stops growing at LOG_CAP.
pathway_grid <- function(cells, rows, columns, title = NULL, subtitle = NULL, tones = NULL,
                         chosen = NULL, fill_name = "NES", fill_limit = NES_LIMIT,
                         fill_breaks = c(-2, 0, 2), size_name = "FDR", column_labels = TRUE,
                         min_block_mm = 0, column_mm = GRID_COLUMN_MM, row_mm = GRID_ROW_MM,
                         side_columns = FALSE) {
  column_blocks <- unique(columns$column_block)
  # A position in the margin left of the first column block, mm from its edge, as a share of the
  # block's width (I(), which no scale trains, so the margin never widens the block).
  first_block_mm <- column_mm * sum(columns$column_block == column_blocks[1])
  margin_x <- \(mm) I(-mm / first_block_mm)
  row_blocks <- levels(droplevels(rows$block))
  place <- \(d) {
    mutate(d,
      across(any_of("term"), \(x) factor(x, rev(rows$term))),
      across(any_of("column"), \(x) factor(x, columns$column)),
      block = factor(block, row_blocks), column_block = factor(column_block, column_blocks)
    )
  }
  dots <- cells |>
    inner_join(select(rows, term, block), by = "term") |>
    inner_join(select(columns, column, column_block), by = "column") |>
    mutate(log_p = pmin(-log10(p), LOG_CAP)) |>
    place()
  # One band tile per row and column, a cell wide, so a row's band runs unbroken across a block.
  shaded <- if (has_name(rows, "shade")) {
    select(rows, term, block, shade) |>
      filter(!is.na(shade)) |>
      cross_join(select(columns, column, column_block)) |>
      place()
  }
  band <- if (NROW(shaded)) geom_tile(data = shaded, fill = shaded$shade, height = 0.88)
  # The chosen boxes: one per column and run of neighbouring rows it chose. A block's y runs from 1
  # at its bottom row, so the row k from the top of n sits at n - k + 1.
  boxes <- if (NROW(chosen)) {
    rows |>
      mutate(k = row_number(), n = n(), .by = block) |>
      select(block, term, k, n) |>
      inner_join(chosen, by = c("block", "term")) |>
      inner_join(
        mutate(columns, x = row_number(), .by = column_block) |> select(column, column_block, x),
        by = "column"
      ) |>
      arrange(block, column, k) |>
      mutate(run = cumsum(c(1, diff(k) != 1)), .by = c(block, column)) |>
      summarise(
        xmin = x[1] - 0.44, xmax = x[1] + 0.44, ymin = n[1] - max(k) + 0.5,
        ymax = n[1] - min(k) + 1.5,
        .by = c(block, column_block, column, run)
      ) |>
      place()
  }
  box <- if (NROW(boxes)) {
    geom_rect(aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax), boxes,
      inherit.aes = FALSE, fill = NA, colour = "black", linewidth = 0.45
    )
  }
  # The side columns' centres; without an FDR B/C column the fibre column takes its place.
  models_column <- side_columns && has_name(rows, "fdr_bc")
  side_mm <- if (models_column) SIDE_MM else SIDE_MM - (SIDE_MM[["fibre"]] - SIDE_MM[["models"]])
  # Each set's database as a square in the label's margin, just left of the first column block or
  # of the side columns.
  square_mm <- if (side_columns) side_mm[["square"]] else 1.7
  squares <- if (has_name(rows, "collection")) {
    rows |>
      filter(!is.na(collection)) |>
      transmute(
        term, block, collection,
        column_block = column_blocks[1], x = margin_x(square_mm)
      ) |>
      place()
  }
  square <- if (NROW(squares)) {
    list(
      geom_point(aes(x, term, colour = collection), squares,
        inherit.aes = FALSE, shape = 15, size = 1.5,
        # Keys every database in the scale's limits, so grid_with_bars() can add those only the
        # bars use.
        show.legend = c(colour = TRUE, size = FALSE)
      ),
      scale_colour_manual(values = DATABASE_COLOURS, name = "Database", guide = DATABASE_GUIDE)
    )
  }
  side <- if (side_columns) {
    sides <- rows |>
      transmute(term, block, column_block = column_blocks[1], fibre_r) |>
      place()
    headers <- tibble(
      x = margin_x(side_mm[c("fibre", if (models_column) "models")]),
      label = c("Fibre\nr", if (models_column) "FDR\nB/C"),
      block = row_blocks[1], column_block = column_blocks[1]
    ) |>
      place()
    models <- if (models_column) {
      m <- rows |>
        filter(!is.na(fdr_bc)) |>
        transmute(term, block,
          column_block = column_blocks[1], log_p = pmin(-log10(fdr_bc), LOG_CAP),
          sig = fdr_bc <= ALPHA
        ) |>
        place()
      list(
        geom_point(aes(margin_x(side_mm[["models"]]), term, size = log_p), m,
          inherit.aes = FALSE, shape = 21, fill = "grey70", colour = "grey55", stroke = 0.2
        ),
        geom_point(aes(margin_x(side_mm[["models"]]), term, size = log_p), filter(m, sig),
          inherit.aes = FALSE, shape = 21, fill = NA, colour = "black", stroke = 0.55
        )
      )
    }
    list(
      geom_tile(aes(margin_x(side_mm[["fibre"]]), term), sides,
        inherit.aes = FALSE, fill = fibre_shade(sides$fibre_r),
        width = I(SIDE_COLUMN_MM / first_block_mm), height = 0.88
      ),
      geom_text(aes(margin_x(side_mm[["fibre"]]), term, label = fibre_label(fibre_r)), sides,
        inherit.aes = FALSE, size = TEXT_MM,
        colour = if_else(abs(sides$fibre_r) > 0.6, "white", "grey10")
      ),
      models,
      geom_text(aes(x, Inf, label = label), headers,
        inherit.aes = FALSE, size = TEXT_MM, fontface = "bold", lineheight = 0.85, vjust = -0.3
      )
    )
  }
  ggplot(dots, aes(column, term)) +
    band +
    geom_point(aes(size = log_p, fill = value), shape = 21, colour = "grey55", stroke = 0.2) +
    geom_point(aes(size = log_p), filter(dots, sig),
      shape = 21, fill = NA, colour = "black", stroke = 0.55
    ) +
    box +
    square +
    side +
    ggh4x::facet_grid2(block ~ column_block,
      scales = "free", space = "free", switch = "y",
      strip = contrast_strips(tones[column_blocks], tones[row_blocks])
    ) +
    ggh4x::force_panelsizes(
      cols = unit(column_mm * table(columns$column_block)[column_blocks], "mm"),
      rows = unit(block_mm(rows, min_block_mm, row_mm), "mm")
    ) +
    # Order pinned from rows and columns, so a layer that lacks some rows cannot reorder a facet.
    scale_y_discrete(
      limits = \(x) intersect(rev(rows$term), x), labels = deframe(select(rows, term, label)),
      expand = expansion(add = 0.6)
    ) +
    scale_x_discrete(
      limits = \(x) intersect(columns$column, x), labels = deframe(select(columns, column, label))
    ) +
    scale_fill_distiller(
      palette = "PiYG", direction = 1, limits = c(-fill_limit, fill_limit), oob = scales::squish,
      breaks = fill_breaks, name = fill_name,
      guide = guide_colourbar(
        order = 3, barwidth = unit(16, "mm"), barheight = unit(2.4, "mm"), position = "bottom",
        theme = theme(legend.title.position = "top")
      )
    ) +
    scale_size(
      range = c(0.5, 3.2), limits = c(0, LOG_CAP),
      breaks = -log10(c(0.1, 0.05, 0.01, 10^-LOG_CAP)),
      labels = c("0.1", "0.05", "0.01", paste0("≤ 1e-", LOG_CAP)), name = paste("Area:", size_name),
      guide = guide_legend(
        order = 1, nrow = 1, override.aes = list(fill = "grey65", colour = "grey55")
      )
    ) +
    coord_cartesian(clip = "off") +
    labs(x = NULL, y = NULL, title = title, subtitle = subtitle) +
    theme_figure() +
    KEY_THEME +
    theme(
      panel.grid.major = element_blank(),
      panel.border = element_rect(fill = NA, colour = "grey20", linewidth = 0.3),
      axis.ticks = element_blank(),
      # .left, since the theme's own left-axis margin would override a plain axis.text.y one.
      axis.text.y.left = element_text(
        size = 6, colour = "grey10", lineheight = 0.85,
        margin = margin(r = if (NROW(squares)) square_mm + 1.3 else 1, unit = "mm")
      ),
      axis.text.x = if (column_labels) {
        element_text(size = 6, face = "bold", colour = "black", angle = 90, hjust = 1, vjust = 0.5)
      } else {
        element_blank()
      },
      strip.placement = "outside",
      strip.text = element_text(size = 6.4, face = "bold", margin = margin(2, 2, 2, 2)),
      strip.text.y.left = element_text(angle = 90), panel.spacing.y = unit(0.8, "mm"),
      panel.spacing.x = unit(BLOCK_GAP_MM, "mm")
    )
}

# A pathway_grid()'s blocks in mm, top to bottom; their sum and the 0.8 mm between blocks are the
# grid's body, to which a figure adds its title, column labels and keys.
block_mm <- function(rows, min_block_mm = 0, row_mm = GRID_ROW_MM) {
  blocks <- levels(droplevels(rows$block))
  pmax(row_mm * table(rows$block)[blocks], min_block_mm)
}
grid_body_mm <- \(rows, row_mm = GRID_ROW_MM) {
  sum(block_mm(rows, row_mm = row_mm)) + 0.8 * (nlevels(droplevels(rows$block)) - 1)
}

# Column strips of the contrast and trait grids, keyed to contrast_strips(); Contrast falls back
# to grey. BLOCK_KEYS does the same for Figure 1's row blocks and the trait column blocks.
SEX_TRAIT_TONES <- c(`Female traits` = "PAS_vs_VEH_female", `Male traits` = "PAS_vs_VEH_male")
BLOCK_KEYS <- c(
  set_names(names(CONTRAST_SHORT), CONTRAST_SHORT),
  MitoCarta = "MitoCarta", SEX_TRAIT_TONES
)

# The columns the contrast and trait grids share, for the sets in terms: the fgsea result in each
# contrast, then the association fgsea at each trait in females and in males, one row per cell in
# column order. column, column_block and label are pathway_grid()'s columns; fdr is BH.
contrast_trait_cells <- function(enr, terms) {
  contrasts <- enr$results |>
    filter(term %in% terms) |>
    transmute(
      column_block = "Contrast", column = contrast, label = CONTRAST_SHORT[contrast], contrast,
      term, collection, universe, NES, p, fdr = padj, shown
    )
  traits <- enr$association_fgsea |>
    filter(term %in% terms) |>
    transmute(
      column_block = names(SEX_TRAIT_TONES)[match(sex, SEX_NAMES)],
      column = paste(sex, phenotype), label = TRAIT_SHORT[phenotype], sex, phenotype, term,
      collection, universe, NES, p = fgsea_p, fdr = fgsea_fdr, shown
    )
  bind_rows(contrasts, traits) |>
    arrange(
      factor(column_block, c("Contrast", names(SEX_TRAIT_TONES))),
      match(contrast, COMPARISON_CONTRASTS), match(phenotype, names(TRAIT_SHORT))
    ) |>
    relocate(sex, phenotype, .after = contrast)
}

# Each set once per figure: block by block in factor order, the first n candidates (already in
# display order) that no earlier block lists.
list_once <- function(candidates, n) {
  reduce(levels(candidates$block), \(listed, b) {
    new <- candidates |>
      filter(block == b, !term %in% listed$term) |>
      slice_head(n = n)
    bind_rows(listed, new)
  }, .init = candidates[0, ])
}

# Figure 1's rows: the sets each comparison contrast shows (fgsea FDR <= 0.05, one per group of
# sets sharing their leading edges), full-proteome sets under the contrast that shows them by FDR
# then p, and in the last block the six MitoCarta sets with the smallest p in a contrast that shows
# them, grouped by that contrast; a set listed once, at most six a block. Each row carries the test
# that chose it, its fibre r there and its FDR under models B and C.
contrast_rows <- function(enr, sens) {
  keys <- BLOCK_KEYS[c(CONTRAST_SHORT, "MitoCarta")]
  shades <- scales::alpha(c(contrast_tone("fill"), MitoCarta = "grey85"), 0.5)
  tones <- c(contrast_tone("line"), DATABASE_COLOURS["MitoCarta"])
  by_contrast <- enr$results |>
    filter(universe == "full", shown) |>
    arrange(factor(contrast, COMPARISON_CONTRASTS), padj, p) |>
    transmute(block = CONTRAST_SHORT[contrast], term, collection)
  mitocarta <- enr$results |>
    filter(universe == "mito", shown) |>
    slice_min(p, n = 1, by = term, with_ties = FALSE) |>
    arrange(p) |>
    transmute(block = "MitoCarta", term, collection)
  rows <- bind_rows(by_contrast, mitocarta) |>
    mutate(block = factor(block, names(keys))) |>
    list_once(6)
  chosen <- enr$results |>
    filter(shown) |>
    mutate(block = if_else(universe == "mito", "MitoCarta", CONTRAST_SHORT[contrast])) |>
    semi_join(mutate(rows, block = as.character(block)), by = c("block", "term")) |>
    slice_min(p, n = 1, by = term, with_ties = FALSE) |>
    select(term, contrast, universe, NES, padj, leading_edge)
  fibre <- enr$fibre_r |>
    filter(test == "contrast") |>
    select(term, contrast, universe, r, p_fibre = p)
  rows <- rows |>
    left_join(chosen, by = "term") |>
    left_join(fibre, by = c("term", "contrast", "universe")) |>
    left_join(
      select(sens$set_fdr, term, contrast, universe, fdr_B, fdr_C),
      by = c("term", "contrast", "universe")
    ) |>
    # The MitoCarta sets each contrast chose sit together, so one box marks them.
    arrange(block, if_else(block == "MitoCarta", match(contrast, COMPARISON_CONTRASTS), 0L)) |>
    mutate(
      key = contrast, code = unname(CONTRAST_SHORT[contrast]), fibre_r = r,
      fdr_bc = pmax(fdr_B, fdr_C), label = set_label(term, GRID_LABEL_CHARACTERS),
      shade = unname(shades[keys[as.character(block)]]),
      tone = unname(tones[keys[as.character(block)]])
    )
  stopifnot(!anyNA(select(rows, contrast, r, fdr_B, fdr_C)))
  rows
}

# Figure 3's rows: Figure 1's rows whose leading edge does not follow the fibre score and that hold
# under models B and C.
figure_3_rows <- \(rows) filter(rows, abs(fibre_r) < FIBRE_R, fdr_bc <= ALPHA)

# Figure 2's rows (and, with skip empty, Supplementary Figure 3's): the sets each trait shows
# within each sex (fgsea on the association t, FDR <= 0.05, one per group of overlapping sets),
# per trait the first per_sex a sex shows, female then male, by FDR then p; sets in skip and sets
# listed earlier are passed over. Each row carries the test that chose it and its fibre r there;
# models B and C were not fitted for traits. label_width is where its name wraps.
trait_rows <- function(enr, per_sex, skip = character(), label_width = GRID_LABEL_CHARACTERS) {
  shades <- set_names(scales::alpha(SEX_COLOURS, 0.14), SEX_NAMES)
  assoc <- enr$association_fgsea |>
    mutate(trait = factor(TRAIT_SHORT[phenotype], TRAIT_SHORT))
  rows <- assoc |>
    filter(shown, !term %in% skip) |>
    arrange(trait, sex, fgsea_fdr, fgsea_p) |>
    mutate(block = factor(paste(trait, sex), unique(paste(trait, sex)))) |>
    list_once(per_sex) |>
    transmute(
      block = trait, term, collection, sex, phenotype, universe, NES, padj = fgsea_fdr,
      leading_edge, key = paste(sex, phenotype),
      code = paste(TRAIT_SHORT[phenotype], names(SEX_NAMES)[match(sex, SEX_NAMES)]),
      tone = unname(SEX_COLOURS[str_to_title(sex)]), shade = unname(shades[sex])
    ) |>
    left_join(
      enr$fibre_r |>
        filter(test == "phenotype") |>
        select(term, sex, phenotype, universe, r, p_fibre = p),
      by = c("term", "sex", "phenotype", "universe")
    ) |>
    mutate(fibre_r = r, label = set_label(term, label_width))
  stopifnot(!anyNA(rows$r))
  rows
}

# Significant sets in each column of the contrast and trait grids (contrast_trait_cells()), by
# direction and database: all at FDR <= ALPHA, and the distinct ones (one per group of sets sharing
# a leading edge) that count_bars() draws.
column_counts <- function(enr) {
  contrast_trait_cells(enr, union(enr$results$term, enr$association_fgsea$term)) |>
    filter(fdr <= ALPHA) |>
    mutate(direction = if_else(NES > 0, "up", "down")) |>
    summarise(
      distinct_fdr_le_0.05 = sum(shown), all_fdr_le_0.05 = n(),
      .by = c(column_block, column, label, contrast, sex, phenotype, direction, collection)
    )
}

# Set counts under a pathway_grid(), after HRvLR's Figures 3D and 6B: one bar per column, its up
# sets above zero and its down sets below, each stacked by database, the count at each end; the
# column names sit under the bars. Each column block has its own y scale, its ticks printed in the
# gap to its left. counts holds column, direction ("up" or "down"), collection and n; columns is
# the grid's columns and column_mm its column width.
count_bars <- function(counts, columns, column_mm = GRID_COLUMN_MM) {
  column_blocks <- unique(columns$column_block)
  place <- \(d) {
    mutate(d,
      column = factor(column, columns$column), column_block = factor(column_block, column_blocks)
    )
  }
  bars <- counts |>
    filter(n > 0) |>
    inner_join(select(columns, column, column_block), by = "column") |>
    mutate(
      value = if_else(direction == "up", n, -n),
      collection = factor(collection, names(DATABASE_COLOURS))
    ) |>
    place()
  # Both ends of every bar get a count, 0 where the direction has no sets.
  totals <- select(columns, column, column_block) |>
    cross_join(tibble(direction = c("up", "down"))) |>
    left_join(
      bars |>
        mutate(column = as.character(column)) |>
        summarise(n = sum(n), .by = c(column, direction)),
      by = c("column", "direction")
    ) |>
    mutate(n = coalesce(n, 0L), value = if_else(direction == "up", n, -n)) |>
    place()
  # Per block: room above and below the bars for their counts, and ticks within the bars' range.
  axes <- totals |>
    summarise(low = min(value), high = max(value), .by = column_block) |>
    arrange(column_block) |>
    mutate(
      limits = map2(low, high, \(lo, hi) c(lo, hi) + c(-0.3, 0.3) * (hi - lo)),
      breaks = map2(low, high, \(lo, hi) keep(pretty(c(lo, hi), 3), \(b) b >= lo & b <= hi))
    )
  ticks <- unnest(select(axes, column_block, breaks), breaks)
  ggplot(bars, aes(column, value)) +
    geom_col(aes(fill = collection), width = 0.5) +
    geom_hline(yintercept = 0, linewidth = 0.3) +
    geom_text(
      aes(label = n, vjust = if_else(direction == "up", -0.35, 1.35)), totals,
      size = TEXT_MM, fontface = "bold"
    ) +
    geom_text(aes(-Inf, breaks, label = abs(breaks)), ticks,
      hjust = 1.25, size = TEXT_MM, colour = "grey15", inherit.aes = FALSE
    ) +
    ggh4x::facet_grid2(. ~ column_block, scales = "free", space = "free_x", independent = "y") +
    ggh4x::facetted_pos_scales(y = pmap(select(axes, limits, breaks), \(limits, breaks) {
      scale_y_continuous(limits = limits, breaks = breaks, expand = expansion(0))
    })) +
    ggh4x::force_panelsizes(
      cols = unit(column_mm * table(columns$column_block)[column_blocks], "mm"),
      rows = unit(BAR_MM, "mm")
    ) +
    scale_x_discrete(
      limits = \(x) intersect(columns$column, x), labels = deframe(select(columns, column, label))
    ) +
    scale_fill_manual(values = DATABASE_COLOURS, name = "Database", guide = DATABASE_GUIDE) +
    coord_cartesian(clip = "off") +
    labs(x = NULL, y = sprintf("Sets, FDR ≤ %s\ndown · up", ALPHA)) +
    theme_figure() +
    KEY_THEME +
    theme(
      strip.text = element_blank(), panel.spacing = unit(BLOCK_GAP_MM, "mm"),
      panel.grid.major.x = element_blank(),
      panel.grid.major.y = element_line(linewidth = 0.2, colour = "grey90"),
      panel.border = element_rect(fill = NA, colour = "grey20", linewidth = 0.3),
      axis.text.x = element_text(
        size = 6, face = "bold", colour = "black", angle = 90, hjust = 1, vjust = 0.5
      ),
      axis.text.y = element_blank(), axis.ticks.length.y = unit(0, "mm"),
      axis.title.y = element_text(
        size = 6, face = "bold", lineheight = 1, margin = margin(r = 4, unit = "mm")
      ),
      plot.margin = margin(t = 1)
    )
}

# Figure 1: the grid over its count bars, the grid's keys (every database, as the bars use
# them all) stacked in the empty corner under its row labels, left of the bars.
grid_with_bars <- function(grid, bars) {
  keys <- grid +
    expand_limits(colour = names(DATABASE_COLOURS)) +
    guides(colour = guide_legend(order = 2, nrow = 3, override.aes = list(size = 2.6))) +
    theme(legend.box = "vertical", legend.box.just = "right", legend.spacing.y = unit(1.5, "mm"))
  keys <- ggplotGrob(keys)
  keys <- keys$grobs[[which(keys$layout$name == "guide-box-bottom")]]
  bars <- bars + theme(legend.position = "none") +
    inset_element(keys,
      left = unit(0, "npc") - unit(52, "mm"), right = unit(0, "npc") - unit(16, "mm"),
      bottom = unit(0, "npc") - unit(12, "mm"), top = unit(1, "npc"), align_to = "panel",
      clip = FALSE
    )
  grid + theme(legend.position = "none") + free(bars, type = "label", side = "l") +
    plot_layout(ncol = 1)
}

# The leading-edge heatmaps' inputs. Mice in heatmap order (group, then mouse number) with the
# fibre score's z within sex, the MitoCarta share and each phenotype's z within sex; and every
# protein fgsea ranked, one per gene, with its effect at each contrast (log2 FC) or trait
# (association slope), keyed by contrast or "sex phenotype", and its within-group r with the fibre
# score (03_Enrichment's protein_fibre_r).
heatmap_data <- function(fit, pellet, observed, protein_fibre_r) {
  stopifnot(identical(fit$phenotypes$mouse, fit$targets$mouse))
  mice <- as_tibble(fit$targets) |>
    select(sample_id, sex, group) |>
    bind_cols(fit$phenotypes[PHENOTYPES]) |>
    left_join(select(pellet, sample_id, go_muscle_fiber, mito_share), by = "sample_id") |>
    mutate(across(c(go_muscle_fiber, all_of(PHENOTYPES)), \(x) c(scale(x))), .by = sex) |>
    rename(fibre_z = go_muscle_fiber) |>
    arrange(factor(group, FIGURE_GROUPS), sample_id)
  stats <- bind_rows(
    fit$protein_contrasts |>
      filter(contrast %in% COMPARISON_CONTRASTS) |>
      filter(one_per_gene(feature, gene, AveExpr), .by = c(universe, contrast)) |>
      transmute(key = contrast, universe, feature, gene, effect = logFC),
    fit$protein_associations |>
      filter(one_per_gene(feature, gene, AveExpr), .by = c(universe, sex, phenotype)) |>
      transmute(key = paste(sex, phenotype), universe, feature, gene, effect = estimate)
  ) |>
    left_join(
      select(protein_fibre_r, universe, feature, fibre_r = r),
      by = c("universe", "feature"), relationship = "many-to-one", unmatched = "drop"
    )
  stopifnot(!anyNA(mice), !anyNA(stats$fibre_r))
  list(fit = fit, mice = mice, stats = stats, observed = observed)
}

LE_VALUE_COLOURS <- \(clip) {
  circlize::colorRamp2(
    c(-clip, -clip / 2, 0, clip / 2, clip),
    c("#C51B7D", "#F1B6DA", "#F7F7F7", "#B8E186", "#4D9221")
  )
}
LE_FIBRE_COLOURS <- circlize::colorRamp2(c(-1.8, 0, 1.8), c("white", "grey60", "grey10"))
LE_FIBRE_R_COLOURS <- circlize::colorRamp2(c(0, 1), FIBRE_RAMP)
LE_MITO_COLOURS <- \(mice) circlize::colorRamp2(range(mice$mito_share), c("#F3EADF", "#7F5A2A"))
LE_TRAIT_COLOURS <- circlize::colorRamp2(c(-1.8, 0, 1.8), c("white", "#80CDC1", "#01665E"))
LE_CLIP <- 1.5
LE_MAX_PROTEINS <- 8
LE_SLICE_GAP_MM <- 0.9
# The group bar, and the fibre, MitoCarta and trait bars twice its height so their shades read.
LE_ANNOTATION_MM <- c(1.6, 3.2, 3.2)
LE_TRAIT_MM <- 3.2
# Column titles, the annotation bars and the mouse numbers, without trait bars.
LE_HEADER_MM <- 17
le_header_mm <- \(traits) LE_HEADER_MM + length(traits) * (LE_TRAIT_MM + 0.4)
# A protein not detected in a mouse: a white dot with a dark edge, seen on any cell colour.
le_undetected <- \(x, y, size = 0.7) {
  grid::grid.points(x, y,
    pch = 21, size = unit(size, "mm"), gp = grid::gpar(col = "grey15", fill = "white", lwd = 0.5)
  )
}

# Each set's leading-edge proteins with the largest |effect| at its key, at most n (Inf for all).
leading_edge_proteins <- function(sets, stats, n = LE_MAX_PROTEINS) {
  sets |>
    transmute(term, key, universe, gene = str_split(leading_edge, ";")) |>
    unnest(gene) |>
    inner_join(stats, by = c("key", "universe", "gene")) |>
    slice_max(abs(effect), n = n, by = term, with_ties = FALSE)
}

# Leading-edge heatmap after HRvLR: one slice per set (sets holds term, key, universe,
# leading_edge, code, NES, padj, block and tone, in display order), its proteins' log2 abundance
# minus their mean over the own sex's vehicle mice (clipped at LE_CLIP), columns split by group
# and ordered by mouse number, a dot where the protein was not detected in that mouse, and a strip
# beside each protein shaded by its absolute fibre r. data is heatmap_data(); traits (phenotypes)
# add one top bar each, the trait's z within sex.
leading_edge_heatmap <- function(sets, data, column_mm = 2.45, row_mm = 1.95,
                                 traits = character()) {
  proteins <- leading_edge_proteins(sets, data$stats)
  mice <- data$mice
  values <- map(seq_len(nrow(proteins)), \(i) {
    data$fit$E_norm[[proteins$universe[i]]][proteins$feature[i], mice$sample_id, drop = FALSE]
  }) |>
    reduce(rbind)
  vehicle_mean <- vapply(c(F = "VEH_F", M = "VEH_M"), \(g) {
    rowMeans(values[, mice$group == g, drop = FALSE])
  }, numeric(nrow(values)))
  values <- values - vehicle_mean[, mice$sex]
  undetected <- data$observed[proteins$feature, mice$sample_id] == 0
  titles <- sets |>
    transmute(term, title = sprintf(
      "%s\n%s  NES %.2f  FDR %s", str_wrap(set_label(term), 24), code, NES,
      map_chr(signif(padj, 1), \(x) format(x, scientific = x < 1e-4))
    )) |>
    deframe()
  pt <- \(size, ...) grid::gpar(fontsize = size, fontfamily = "Helvetica", ...)
  ComplexHeatmap::Heatmap(pmin(pmax(values, -LE_CLIP), LE_CLIP),
    col = LE_VALUE_COLOURS(LE_CLIP), show_heatmap_legend = FALSE,
    cluster_rows = TRUE, cluster_row_slices = FALSE, show_row_dend = FALSE,
    cluster_columns = FALSE,
    row_split = factor(titles[proteins$term], titles),
    row_title_rot = 0, row_title_gp = pt(5.5), row_gap = unit(LE_SLICE_GAP_MM, "mm"),
    row_labels = proteins$gene, row_names_gp = pt(5.5, fontface = "italic"),
    column_split = factor(mice$group, FIGURE_GROUPS),
    column_title = c("F VEH", "F PAS", "M VEH", "M PAS"),
    column_title_gp = pt(6, fontface = "bold"), column_gap = unit(0.7, "mm"),
    column_labels = str_sub(mice$sample_id, -1), column_names_gp = pt(5.5),
    column_names_rot = 0, column_names_centered = TRUE,
    top_annotation = ComplexHeatmap::HeatmapAnnotation(
      df = data.frame(
        group = mice$group, fibre = mice$fibre_z, mito = mice$mito_share, mice[traits],
        check.names = FALSE
      ),
      col = c(
        list(group = GROUP_COLOURS, fibre = LE_FIBRE_COLOURS, mito = LE_MITO_COLOURS(mice)),
        set_names(rep(list(LE_TRAIT_COLOURS), length(traits)), traits)
      ),
      show_legend = FALSE, annotation_label = c("", "Fibre", "Mito %", TRAIT_SHORT[traits]),
      annotation_name_gp = pt(6), annotation_name_side = "left",
      annotation_height = unit(c(LE_ANNOTATION_MM, rep(LE_TRAIT_MM, length(traits))), "mm"),
      simple_anno_size_adjust = TRUE, gap = unit(0.4, "mm")
    ),
    left_annotation = ComplexHeatmap::rowAnnotation(
      block = sets$block[match(proteins$term, sets$term)], fibre = abs(proteins$fibre_r),
      col = list(block = deframe(distinct(sets, block, tone)), fibre = LE_FIBRE_R_COLOURS),
      show_legend = FALSE, show_annotation_name = FALSE,
      annotation_width = unit(c(0.9, 1.4), "mm"), simple_anno_size_adjust = TRUE,
      gap = unit(0.4, "mm")
    ),
    cell_fun = \(j, i, x, y, width, height, fill) {
      if (undetected[i, j]) le_undetected(x, y)
    },
    rect_gp = grid::gpar(col = "white", lwd = 0.3),
    width = unit(nrow(mice) * column_mm, "mm"), height = unit(nrow(values) * row_mm, "mm")
  )
}

# The leading-edge heatmap's keys in one horizontal row; strips (block, tone) keys the left strip,
# and the trait key is drawn when the heatmap has trait bars.
leading_edge_legends <- function(mice, strips, traits = character()) {
  key <- \(col, title, at) {
    ComplexHeatmap::Legend(
      col_fun = col, title = title, at = at, direction = "horizontal",
      title_gp = grid::gpar(fontsize = 5.5), labels_gp = grid::gpar(fontsize = 5.5),
      legend_width = unit(16, "mm"), grid_height = unit(1.6, "mm"), title_position = "topleft"
    )
  }
  keys <- compact(list(
    key(LE_VALUE_COLOURS(LE_CLIP), "log2 vs own-sex VEH (clipped)", c(-LE_CLIP, 0, LE_CLIP)),
    key(LE_FIBRE_COLOURS, "Fibre score (z within sex)", c(-1.8, 0, 1.8)),
    key(LE_MITO_COLOURS(mice), "MitoCarta share (%)", round(range(mice$mito_share))),
    if (length(traits)) key(LE_TRAIT_COLOURS, "Trait (z within sex)", c(-1.8, 0, 1.8)),
    key(LE_FIBRE_R_COLOURS, "Protein absolute fibre r", c(0, 0.5, 1)),
    ComplexHeatmap::Legend(
      labels = as.character(strips$block), title = "Left strip",
      legend_gp = grid::gpar(fill = strips$tone),
      title_gp = grid::gpar(fontsize = 5.5), labels_gp = grid::gpar(fontsize = 5.5),
      nrow = 1, grid_height = unit(1.6, "mm"), grid_width = unit(2, "mm"),
      title_position = "topleft"
    ),
    ComplexHeatmap::Legend(
      labels = "not detected", graphics = list(\(x, y, w, h) le_undetected(x, y, 1)),
      labels_gp = grid::gpar(fontsize = 5.5)
    )
  ))
  ComplexHeatmap::packLegend(list = keys, direction = "horizontal", column_gap = unit(5, "mm"))
}

# Sets as leading-edge heatmaps in `columns` side-by-side columns of slices (split where the
# columns' heights balance), the keys below, width_mm wide, with trait bars for traits and, when
# given, a title and subtitle in the panel style. Returns the plot and its height.
leading_edge_panel <- function(sets, data, width_mm, columns = 1, row_mm = 1.95,
                               column_mm = 2.45, traits = character(), title = NULL,
                               subtitle = NULL) {
  header_mm <- le_header_mm(traits)
  drawn <- count(leading_edge_proteins(sets, data$stats), term, name = "proteins")
  sets <- left_join(select(sets, -any_of("proteins")), drawn, by = "term")
  height <- \(i) sum(sets$proteins[i]) * row_mm + (length(i) - 1) * LE_SLICE_GAP_MM
  cut <- if (columns == 1) {
    nrow(sets)
  } else {
    which.min(map_dbl(seq_len(nrow(sets) - 1), \(k) {
      max(height(seq_len(k)), height(seq(k + 1, nrow(sets))))
    }))
  }
  parts <- discard(list(seq_len(cut), seq_len(nrow(sets))[-seq_len(cut)]), is_empty)
  body_mm <- max(map_dbl(parts, height)) + header_mm
  column_grob <- \(i) {
    bottom <- body_mm - header_mm - height(i) + 0.5
    grid::grid.grabExpr(
      ComplexHeatmap::draw(leading_edge_heatmap(sets[i, ], data, column_mm, row_mm, traits),
        padding = unit(c(bottom, 0.5, 0.5, 0.5), "mm")
      ),
      width = unit(width_mm / length(parts), "mm"), height = unit(body_mm, "mm")
    )
  }
  legend_grob <- grid::grid.grabExpr(
    ComplexHeatmap::draw(leading_edge_legends(data$mice, distinct(sets, block, tone), traits)),
    width = unit(width_mm, "mm"), height = unit(8, "mm")
  )
  columns <- wrap_plots(map(parts, \(i) wrap_elements(full = column_grob(i))), nrow = 1)
  list(
    plot = wrap_plots(columns, wrap_elements(full = legend_grob),
      ncol = 1, heights = c(body_mm, 8)
    ) +
      plot_annotation(title = title, subtitle = subtitle, theme = theme_figure()),
    height_mm = body_mm + 8 + if (is.null(title)) 0 else 9
  )
}

# Where a figure lives, HRvLR's way. A main figure is 03_Figures/<name>; each supplementary figure
# is filed with the main figure it supports, under its a_script/supp/ and b_reports/supp/; any other
# name is a folder of 04_Exploratory. Panel scripts are a_script/[supp/]panels/<letter>_<what>.R,
# a supplement's prefixed S<m>_.
FIGURE_OF <- c(
  Supplementary_Figure_1 = "Figure_1", Supplementary_Figure_2 = "Figure_1",
  Supplementary_Figure_3 = "Figure_2", Supplementary_Figure_4 = "Figure_3"
)
path_of <- \(...) do.call(file.path, as.list(c(...)))
figure_paths <- function(name) {
  kind <- case_when(
    name %in% names(FIGURE_OF) ~ "supp", str_starts(name, "Figure_") ~ "main",
    .default = "exploratory"
  )
  home <- switch(kind,
    supp = here("03_Figures", FIGURE_OF[[name]]),
    main = here("03_Figures", name),
    exploratory = here("04_Exploratory", name)
  )
  sub <- if (kind == "supp") "supp"
  table <- if (kind == "exploratory") {
    paste0(name, "_Table.xlsx")
  } else {
    paste0("Supplementary_Table_", str_extract(basename(home), "\\d+$"), ".xlsx")
  }
  list(
    kind = kind, home = home,
    script = path_of(home, "a_script", sub, paste0(name, ".R")),
    panels = path_of(home, "a_script", sub, "panels"),
    prefix = if (kind == "supp") paste0("S", str_extract(name, "\\d+$"), "_") else "",
    reports = path_of(home, "b_reports", sub),
    table = file.path(home, "c_data", table),
    legends = switch(kind,
      main = here("03_Figures", "figure_legends.txt"),
      supp = here("03_Figures", "supplementary_legends.txt"),
      exploratory = here("04_Exploratory", "exploratory_legends.txt")
    )
  )
}

# Every run copies the paper's figures, tables and legends to Manuscript/<folder>; the
# exploratory figures stay out.
to_manuscript <- function(files, folder = ".") {
  out <- here("Manuscript", folder)
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  stopifnot(all(file.copy(files, out, overwrite = TRUE)))
}

# A figure's panel scripts, each run in its own environment, as YvO's stitchers do, named by the
# file without its S<m>_ prefix (A_pathways, B_phenotype_pca). With more than one panel each plot
# is tagged by the letter its file name starts with. A panel script returns list(plot, data) and
# may add more; run_panels() adds holds, the script's comment header as one line, for the figure's
# table.
run_panels <- function(name) {
  at <- figure_paths(name)
  files <- list.files(at$panels, paste0("^", at$prefix, "[A-Z]_.+[.]R$"), full.names = TRUE)
  stopifnot(length(files) > 0)
  names(files) <- str_remove(basename(files), paste0("^", at$prefix)) |> str_remove("[.]R$")
  imap(files, \(file, p) {
    panel <- source(file, local = new.env())$value
    if (length(files) > 1) panel$plot <- panel$plot + labs(tag = str_sub(p, 1, 1))
    lines <- readLines(file)
    header <- lines[seq_len(which.min(str_starts(lines, "#")) - 1)]
    panel$holds <- str_squish(paste(str_remove(header, "^# ?"), collapse = " ")) |>
      str_replace_all(c("<=" = "≤", ">=" = "≥"))
    panel
  })
}

# The supplementary figures filed under a main figure, each script run in its own environment;
# each returns its panels, for the main figure's table.
run_supplements <- function(name) {
  supplements <- names(FIGURE_OF)[FIGURE_OF == name]
  map(set_names(supplements), \(s) source(figure_paths(s)$script, local = new.env())$value)
}

# A main figure's title and subtitle, larger than a panel's, and notes printed under it, each note
# wrapped to the figure width; notes_mm is the height the notes take.
NOTE_CHARACTERS <- 175
figure_annotation <- function(title, subtitle = NULL, notes = NULL) {
  plot_annotation(
    title = title, subtitle = subtitle,
    caption = if (length(notes)) paste(str_wrap(notes, NOTE_CHARACTERS), collapse = "\n"),
    theme = theme_figure() + KEY_THEME + theme(
      plot.title = element_text(size = 10.5), plot.subtitle = element_text(size = 7.2),
      plot.caption = element_text(size = 5.5, hjust = 0, colour = "grey20"),
      plot.caption.position = "plot"
    )
  )
}
notes_mm <- \(notes) 2.4 * sum(str_count(str_wrap(notes, NOTE_CHARACTERS), "\n") + 1)

# A main figure at its printed size, as PDF (cairo, which carries Π, ≤ and the markers) and as a
# 300 dpi PNG, in b_reports/ and Manuscript/Main_Figures.
save_figure <- function(plot, name, height_mm) {
  stopifnot(height_mm <= FIGURE_MAX_MM)
  at <- figure_paths(name)
  dir.create(at$reports, recursive = TRUE, showWarnings = FALSE)
  files <- file.path(at$reports, paste0(name, c(".pdf", ".png")))
  ggsave(files[1], plot,
    width = FIGURE_WIDTH_MM, height = height_mm, units = "mm", bg = "white",
    device = grDevices::cairo_pdf
  )
  ggsave(files[2], plot,
    width = FIGURE_WIDTH_MM, height = height_mm, units = "mm", bg = "white", device = ragg::agg_png,
    dpi = 300
  )
  to_manuscript(files, "Main_Figures")
}

# Figure legends: written once, one paragraph per figure opening "<Name>. Title.", panels (A), (B)
# ... lettered on across its pages, as HRvLR writes them: the main figures' in
# 03_Figures/figure_legends.txt, the supplementary figures' in 03_Figures/supplementary_legends.txt
# and the exploratory ones' in 04_Exploratory/exploratory_legends.txt. A number that follows the
# data is written {name} and filled from values; one with no value stops the build. A paper
# figure's filled legend also replaces its paragraph in the Manuscript/ copy of its legends file.
figure_legend <- function(name, values = list()) {
  at <- figure_paths(name)
  paragraphs_of <- \(file) str_split_1(paste(readLines(file), collapse = "\n"), "\n\n+")
  is_this <- \(p) str_starts(p, fixed(paste0(str_replace_all(name, "_", " "), ".")))
  template <- paragraphs_of(at$legends)
  legend <- str_squish(template[is_this(template)])
  stopifnot("no legend for this figure in its legends file" = length(legend) == 1)
  legend <- as.character(str_glue_data(values, legend, .envir = emptyenv()))
  if (at$kind != "exploratory") {
    copy <- here("Manuscript", basename(at$legends))
    paragraphs <- if (file.exists(copy)) paragraphs_of(copy) else template
    paragraphs[is_this(paragraphs)] <- legend
    writeLines(paste(paragraphs, collapse = "\n\n"), copy)
  }
  invisible(legend)
}

# A filled legend as one caption per page, HRvLR's way: split before each panel letter in at, the
# first page under the figure's name and title and every later page headed "<Name>, page k.";
# pages gives each part's page count, and a part's later pages say it continues. Each caption is
# list(heading, body).
page_legends <- function(legend, at = character(), pages = rep(1, length(at) + 1)) {
  title_end <- str_locate(legend, "^[^.]+\\. [^.]*\\.")[, "end"]
  label <- str_extract(legend, "^[^.]+")
  body <- str_sub(legend, title_end + 2)
  starts <- c(1, map_int(at, \(letter) {
    str_locate(body, fixed(paste0("(", letter, ")")))[, "start"]
  }))
  stopifnot(!anyNA(starts), length(pages) == length(starts))
  parts <- str_trim(str_sub(body, starts, c(starts[-1] - 1, -1)))
  part <- rep(seq_along(parts), pages)
  map(seq_along(part), \(k) {
    first <- k == match(part[k], part)
    list(
      heading = if (k == 1) str_sub(legend, 1, title_end) else sprintf("%s, page %d.", label, k),
      body = if (first) parts[part[k]] else "Continued."
    )
  })
}

# Text wrapped by its printed width, word by word, in Helvetica at fontsize, measured on the cairo
# PDF device the pages are written with, whose Helvetica sets wider than the PNG device's.
wrap_mm <- function(text, width_mm, fontsize, face = "plain") {
  grDevices::cairo_pdf(tempfile(fileext = ".pdf"))
  on.exit(grDevices::dev.off())
  gp <- grid::gpar(fontsize = fontsize, fontfamily = "Helvetica", fontface = face)
  printed <- \(x) grid::convertWidth(grid::grobWidth(grid::textGrob(x, gp = gp)), "mm", TRUE)
  reduce(str_split_1(text, " "), \(lines, word) {
    last <- lines[length(lines)]
    trial <- str_trim(paste(last, word))
    if (last == "" || printed(trial) <= width_mm) {
      lines[length(lines)] <- trial
      lines
    } else {
      c(lines, word)
    }
  }, .init = "")
}


# A supplementary figure as A4 portrait pages, HRvLR's way: each page's figure from the top margin
# and its caption (page_legends()) under it, its heading in bold. pages is one plot or a list, one
# per page. A page of fixed-size panels shorter than the page is given its height in figure_mm (NA
# fills the page), so its caption follows it rather than the page foot. One PDF (cairo_pdf,
# onefile) and a 300 dpi PNG per page (<name>_page<k>.png) in b_reports/; a supplementary
# figure's PDF is also copied to Manuscript/.
save_supplement <- function(pages, legends, name, figure_mm = NA) {
  if (is_ggplot(pages) || inherits(pages, "patchwork")) pages <- list(pages)
  stopifnot(length(legends) == length(pages))
  figure_mm <- rep_len(figure_mm, length(pages))
  # The text column, less the caption's indent.
  text_mm <- A4_MM[["width"]] - 2 * PAGE_MARGIN_MM - 3
  line_mm <- CAPTION_PT * 1.25 * 25.4 / 72
  composed <- map(seq_along(pages), \(k) {
    heading <- wrap_mm(legends[[k]]$heading, text_mm, CAPTION_PT, "bold")
    body <- wrap_mm(legends[[k]]$body, text_mm, CAPTION_PT)
    text <- \(lines, face, top) {
      grid::textGrob(paste(lines, collapse = "\n"),
        # Indented by a plot's margin, so the caption's left edge meets the panels'.
        x = unit(5.5, "pt"), y = unit(1, "npc") - unit(top, "mm"), hjust = 0, vjust = 1,
        gp = grid::gpar(
          fontsize = CAPTION_PT, fontfamily = "Helvetica", fontface = face, lineheight = 1.25
        )
      )
    }
    caption <- grid::grobTree(
      text(heading, "bold", 2), text(body, "plain", 2 + length(heading) * line_mm)
    )
    caption_mm <- (length(heading) + length(body)) * line_mm + 4
    heights <- if (is.na(figure_mm[k])) {
      unit(c(1, caption_mm, 0), c("null", "mm", "mm"))
    } else {
      unit(c(figure_mm[k], caption_mm, 1), c("mm", "mm", "null"))
    }
    wrap_elements(full = pages[[k]]) / wrap_elements(full = caption) / plot_spacer() +
      plot_layout(heights = heights) +
      plot_annotation(theme = theme(plot.margin = margin_auto(PAGE_MARGIN_MM, unit = "mm")))
  })
  at <- figure_paths(name)
  dir.create(at$reports, recursive = TRUE, showWarnings = FALSE)
  pdf <- file.path(at$reports, paste0(name, ".pdf"))
  grDevices::cairo_pdf(pdf,
    width = A4_MM[["width"]] / 25.4, height = A4_MM[["height"]] / 25.4, onefile = TRUE
  )
  walk(composed, print)
  grDevices::dev.off()
  # Pages from an earlier, longer render would otherwise linger.
  unlink(list.files(at$reports, paste0("^", name, "(_page\\d+)?[.]png$"), full.names = TRUE))
  png_names <- paste0(name, "_page", seq_along(composed), ".png")
  walk2(composed, png_names, \(p, file) {
    ggsave(file.path(at$reports, file), p,
      width = A4_MM[["width"]], height = A4_MM[["height"]], units = "mm",
      device = ragg::agg_png, dpi = 300, bg = "white"
    )
  })
  if (at$kind == "supp") to_manuscript(pdf, "Supplementary_Figures")
}
