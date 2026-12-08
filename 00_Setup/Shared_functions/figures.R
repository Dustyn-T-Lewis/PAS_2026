# Figure style, ported from HRvLR's 00_Setup/R/theme.R: one type scale, one theme, coloured block
# strips, the dot grid with its count bars and leading-edge bars, panel letters written into the
# titles, and supplementary pages captioned on A4. Every figure and panel script sources this file,
# which sources helpers.R; a composite that writes a table also sources tables.R.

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
# The same contrasts in full, where a figure has the room.
CONTRAST_NAMES <- c(
  PAS_vs_VEH_female = "Female", PAS_vs_VEH_male = "Male", treatment_by_sex = "Treatment × sex"
)
# Each contrast's colour, as the design panel draws it.
CONTRAST_COLOURS <- c(
  PAS_vs_VEH_female = "#D55E00", PAS_vs_VEH_male = "#0072B2", treatment_by_sex = "#7B3294",
  sex_in_VEH = "#737373", sex_in_PAS = "#A6A6A6"
)
# Each trait's colour, taken from HRvLR's phenotype colours: the histology traits in its teal size
# tones (CSA as fCSA, capillaries as mCSA, satellite cells as the composite) and the three
# respiratory conductances in its brown and grey strength tones (press, extension, volume).
TRAIT_COLOURS <- c(
  csa_mean = "#4D7C8A", capillary_density = "#35978F", satellite_cells_per_fiber = "#01665E",
  conductance_sol_pyr = "#7F5A3A", conductance_pla_pyr = "#B08B4F",
  conductance_sol_oct = "#666666"
)
# HRvLR's database colours, with MitoCarta in a brown away from the up and down green and magenta.
DATABASE_COLOURS <- c(
  "GO:BP" = "#45A08F", Reactome = "#2E2A85", Hallmark = "#E6CF7E", KEGG = "#8FCBEA",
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
# The column blocks of the contrast and trait grids.
COLUMN_BLOCKS <- c("Contrast", "Female traits", "Male traits")
TRAIT_BLOCKS <- set_names(COLUMN_BLOCKS[2:3], SEX_NAMES)

# Strip and band colours for blocks of rows or columns, by block name, HRvLR's panel_colours: the
# contrast codes, the column blocks, the traits, MitoCarta and the other row blocks.
panel_colours <- c(
  set_names(CONTRAST_COLOURS[names(CONTRAST_SHORT)], CONTRAST_SHORT),
  `Treatment × sex` = CONTRAST_COLOURS[["treatment_by_sex"]],
  Contrast = "#5B6770", set_names(SEX_COLOURS, TRAIT_BLOCKS), SEX_COLOURS,
  set_names(TRAIT_COLOURS[names(TRAIT_SHORT)], TRAIT_SHORT),
  MitoCarta = DATABASE_COLOURS[["MitoCarta"]], CORUM = "#5B6770", `GO Slim` = "#7A9A3C",
  `Fibre r` = "grey45", `FDR B/C` = "grey45"
)
strong <- \(block) coalesce(unname(panel_colours[as.character(block)]), "grey45")
light <- \(colour, amount = 0.85) str_sub(scales::col_mix(colour, "white", amount), 1, 7)
# Band shade behind a row block of a dot grid.
row_shade <- \(block) light(strong(block), 0.88)
# Pink-green fill for signed values, squished at limit either way.
scale_fill_change <- function(limit, name, ...) {
  scale_fill_distiller(
    palette = "PiYG", direction = 1, limits = c(-1, 1) * limit, breaks = c(-1, 0, 1) * limit,
    oob = scales::squish, name = name, ...
  )
}

# Type scale: panel titles, subtitles, axis and key titles, tick and key text, and long gene or
# pathway lists. pt() gives a level in points for theme elements, text_mm() in mm for geom_text().
type_size <- c(title = 10.5, subtitle = 7.2, label = 7, body = 6.4, dense = 5.6)
pt <- \(level) type_size[[level]]
text_mm <- \(level) pt(level) / .pt

# Subtitles and captions are markdown (ggtext), so lines break with <br>.
theme_figure <- function() {
  theme_bw(base_size = pt("body"), base_family = "Helvetica") +
    theme(
      panel.grid.minor = element_blank(),
      plot.title.position = "panel", plot.caption.position = "plot",
      plot.title = element_text(face = "bold", size = pt("title"), margin = margin(b = 0.5)),
      plot.subtitle = ggtext::element_markdown(
        face = "bold.italic", size = pt("subtitle"), colour = "grey40", lineheight = 1.15,
        margin = margin(b = 1)
      ),
      plot.caption = ggtext::element_markdown(
        hjust = 0, size = pt("dense"), colour = "grey30", lineheight = 1.15
      ),
      axis.title = element_text(face = "bold", size = pt("label")),
      axis.text = element_text(size = pt("body"), colour = "grey15"),
      strip.background = element_blank(),
      strip.text = element_text(face = "bold", size = pt("body")),
      legend.title = element_text(face = "bold", size = pt("label"), colour = "grey20"),
      legend.text = element_text(size = pt("body")),
      legend.key.size = unit(3, "mm"),
      legend.margin = margin(0, 0, 0, 0),
      legend.box.spacing = unit(1, "mm"),
      plot.margin = margin(1.5, 3, 1.5, 1.5)
    )
}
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
# Keys of a composite as full-width rows under it, for figures with more keys than one row holds:
# each argument is one row, a plot or a list of plots whose keys sit side by side, titled to their
# left or, with title = "top", above them. The panels themselves then drop their keys.
key_rows <- function(..., title = "left") {
  key_of <- function(plot) {
    g <- ggplotGrob(plot + theme_key() + theme(legend.title.position = title))
    g$grobs[[which(g$layout$name == "guide-box-bottom")]]
  }
  width_mm <- \(grob) mm_of(\() grid::convertWidth(sum(grob$widths), "mm", valueOnly = TRUE))
  rows <- map(list(...), \(row) {
    if (inherits(row, "ggplot")) row <- list(row)
    keys <- map(row, key_of)
    wrap_plots(map(keys, \(k) wrap_elements(full = k)),
      nrow = 1, widths = map_dbl(keys, width_mm) + 6
    )
  })
  wrap_plots(rows, ncol = 1)
}
# f() run on a null device, so grid can convert units to mm.
mm_of <- function(f) {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  f()
}
# Facet strips for blocks of columns (x) or rows (y), one colour per block in panel order: the
# colour on a light band.
block_strips <- function(x = NULL, y = NULL) {
  band <- \(colours) {
    if (length(colours)) {
      ggh4x::elem_list_rect(fill = light(colours), colour = colours, linewidth = 0.3)
    }
  }
  text <- \(colours, ...) {
    if (length(colours)) ggh4x::elem_list_text(face = "bold", colour = colours, ...)
  }
  ggh4x::strip_themed(
    background_x = band(x), text_x = text(x),
    background_y = band(y), text_y = text(y, angle = rep(90, length(y)))
  )
}

# Panel letters written into the titles, so each letter sits on its title's baseline in the same
# font, hung left of the panel edge so the title text lines up with the subtitle; a patchwork, or a
# list of pages, takes the letter on its first plot. start gives the first letter's position in the
# alphabet.
letter_titles <- function(plots, start = 1) {
  hang <- function(prefix) {
    mm_of(\() {
      grob <- grid::textGrob(prefix, gp = grid::gpar(
        fontsize = pt("title"), fontface = "bold", fontfamily = "Helvetica"
      ))
      grid::convertWidth(grid::grobWidth(grob), "mm", valueOnly = TRUE)
    })
  }
  add <- function(p, letter) {
    if (!inherits(p, "gg") || inherits(p, "patchwork")) {
      p[[1]] <- add(p[[1]], letter)
      return(p)
    }
    prefix <- paste0(letter, "   ")
    p + labs(title = paste0(prefix, get_labs(p)$title)) +
      theme(plot.title = element_text(
        margin = margin(b = 0.5, l = -hang(prefix), unit = "mm")
      ))
  }
  map2(plots, LETTERS[seq_along(plots) + start - 1], add)
}

# p as the labels print it, without scientific notation.
format_p <- \(p) if_else(p < 0.001, "p < 0.001", sprintf("p = %.2g", p))
# Printed numbers take the minus sign, not the hyphen sprintf() writes.
minus_sign <- \(x) str_replace_all(x, "-", "−")

# Readable gene-set names, HRvLR's way. pathway_name() drops the database prefix, puts the name in
# sentence case and restores acronyms (set_abbreviations, HRvLR's table with the names PAS's sets
# add); short_name() takes the hand short name from 00_Setup/Input/set_short_names.csv (keyed by
# the set without its prefix) or else abbreviates the regulation prefixes. Figures show the short
# name; set_label() adds the database as a coloured square, as markdown.
set_abbreviations <- c(
  "Nonsense mediated decay( nmd)?" = "NMD",
  "^Oxidative phosphorylation$" = "OXPHOS",
  "Generation of precursor metabolites and energy" = "Precursor metabolites & energy",
  "Aerobic respiration and respiratory electron transport" = "Aerobic respiration & ETC",
  "Respiratory electron transport" = "Respiratory ETC",
  "Reactive oxygen species pathway" = "ROS pathway",
  "Mtorc1" = "mTORC1",
  "Interferon gamma" = "IFN-γ",
  "Interferon alpha" = "IFN-α",
  "Epithelial mesenchymal transition" = "EMT",
  "Unfolded protein response" = "UPR",
  "Tnfa signaling via nfkb" = "TNFα via NF-κB",
  "Myc targets" = "MYC targets",
  "E2f targets" = "E2F targets",
  "G2m checkpoint" = "G2M checkpoint",
  "Il2 stat5" = "IL2-STAT5",
  "Il6 jak stat3" = "IL6-JAK-STAT3",
  "\\bnf kb\\b" = "NF-κB", "\\bDectin 1\\b" = "Dectin-1",
  "\\bdna\\b" = "DNA", "\\brna\\b" = "RNA", "\\bmrna\\b" = "mRNA",
  "\\btrna\\b" = "tRNA", "\\brrna\\b" = "rRNA", "\\batp\\b" = "ATP",
  "\\bnadh\\b" = "NADH", "\\bph\\b" = "pH", "\\btca\\b" = "TCA",
  "\\bppar\\b" = "PPAR", "\\bgtpase\\b" = "GTPase", "\\bmapk\\b" = "MAPK",
  "\\ber\\b" = "ER", "\\bsrp\\b" = "SRP", "\\bnmd\\b" = "NMD",
  "\\bmhc\\b" = "MHC", "\\bclass ii\\b" = "class II",
  "Complex i\\b" = "Complex I",
  "Class i\\b" = "Class I", "\\bG1 s\\b" = "G1/S", "\\bG2 m\\b" = "G2/M",
  "\\becm\\b" = "ECM",
  "Electron transport chain oxphos system in mitochondria" = "ETC OXPHOS system",
  "Mitochondrial respiratory chain complex" = "Respiratory chain complex",
  "plasma membrane" = "PM",
  "\\bgolgi\\b" = "Golgi", "\\bcopi\\b" = "COPI", "\\bcopii\\b" = "COPII",
  "\\bslc\\b" = "SLC", "\\bcoa\\b" = "CoA", "\\bnf kappab\\b" = "NF-κB",
  "\\bpi3k\\b" = "PI3K", "\\bakt\\b" = "AKT", "\\bmtor\\b" = "mTOR",
  "\\bp53\\b" = "p53", "\\buv\\b" = "UV", "\\btorc1\\b" = "TORC1",
  "\\btcr\\b" = "TCR", "\\bca2\\b" = "Ca²⁺",
  "Protein dna complex" = "Protein-DNA complex",
  "\\bpost translational" = "post-translational",
  "Purine containing" = "Purine-containing",
  # Names in PAS's sets, MitoCarta pathways and CORUM complexes.
  "^C(i|ii|iii|iv|v)\\b" = "Complex \\U\\1", "\\b(ci|cii|ciii|civ|cv)\\b" = "\\U\\1",
  "\\boxphos\\b" = "OXPHOS", "\\bros\\b" = "ROS", "\\brqc\\b" = "(RQC)",
  "\\b(gtse1|tp53|cdh1|cdc20|ddb2|zfand2b|ampk|gsk3b|spop|tnfr2|fceri|nmda|ostc)\\b" = "\\U\\1",
  "\\b(pa700|pa28|bbs|mitrac|cct|tcp1|sdh|dgc|cct6a|cct6b|ii|iii|iv)\\b" = "\\U\\1",
  "\\bstat\\b" = "STAT", "\\bmtrna\\b" = "mtRNA", "\\bfe s\\b" = "Fe-S", "\\bapc c\\b" = "APC/C",
  "\\bcoa3 hspa9 timm44 tim23\\b" = "COA3-HSPA9-TIMM44-TIM23",
  "\\beif2ak4 gcn2\\b" = "EIF2AK4 (GCN2)", "\\bpd l1 cd274\\b" = "PD-L1 (CD274)",
  "^Valine leucine" = "Valine, leucine", "\\bhuntingtons\\b" = "Huntington's",
  " (dependent|mediated|based|localized)\\b" = "-\\1", "\\bhcm\\b" = "(HCM)",
  "\\bec (\\d+) (\\d+) (\\d+) (\\d+)\\b" = "EC \\1.\\2.\\3.\\4",
  "\\bg2\\b" = "G2", "\\big\\b" = "Ig", "\\bostc i\\b" = "OSTC-I"
)
SET_PREFIX <- "^(HALLMARK|GOBP|GOSLIM|REACTOME|KEGG|MITOCARTA|CORUM)_+"
pathway_name <- function(set) {
  s <- str_remove(set, SET_PREFIX) |>
    str_replace_all("_+", " ") |>
    str_squish() |>
    str_to_sentence()
  for (k in names(set_abbreviations)) {
    s <- gsub(k, set_abbreviations[[k]], s, ignore.case = TRUE, perl = TRUE)
  }
  s
}
set_short_names <- readr::read_csv(
  input_path("set_short_names.csv"),
  show_col_types = FALSE
)
short_name <- function(set) {
  hand <- set_short_names$short_name[match(str_remove(set, SET_PREFIX), set_short_names$set)]
  coalesce(
    hand,
    str_replace(pathway_name(set), "^Negative regulation of", "Neg. reg. of") |>
      str_replace("^Positive regulation of", "Pos. reg. of")
  )
}
# A set's database from its prefix; GO Slim and CORUM have no square.
SET_DATABASES <- c(
  GOBP = "GO:BP", REACTOME = "Reactome", HALLMARK = "Hallmark", KEGG = "KEGG",
  MITOCARTA = "MitoCarta"
)
set_database <- \(set) unname(SET_DATABASES[str_extract(set, "^[A-Z]+")])
# Markdown label with the database as a coloured square, for axes drawn with
# ggtext::element_markdown(), and the matching key for a subtitle. Names that repeat within set
# carry the database.
set_label <- function(set, name = short_name(set)) {
  repeated <- name %in% name[duplicated(name)]
  database <- set_database(set)
  paste0(
    if_else(repeated & !is.na(database), paste0(name, " (", database, ")"), name),
    if_else(
      is.na(database), "",
      paste0(" <span style='color:", DATABASE_COLOURS[database], ";font-size:9pt'>■</span>")
    )
  )
}
database_key <- \(databases = names(DATABASE_COLOURS)) {
  paste0(
    "<span style='color:", DATABASE_COLOURS[databases], ";font-size:9pt'>■</span> ", databases,
    collapse = "  "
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
  terms <- c(
    sex = "Sex", treatment = "Treatment", `sex:treatment` = CONTRAST_SHORT[["treatment_by_sex"]]
  )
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
      size = text_mm("dense"), fontface = "bold", colour = "grey25", lineheight = 0.9,
      box.padding = unit(1, "mm"), point.size = 2, point.padding = unit(0.5, "mm"),
      min.segment.length = unit(2, "mm"), segment.size = 0.2, segment.colour = "grey50",
      max.overlaps = Inf, seed = SEED
    ) +
    geom_text(
      aes(Inf, Inf, label = text, fontface = face, vjust = vjust), permanova,
      hjust = 1.04, size = text_mm("dense"), colour = "grey15", inherit.aes = FALSE
    ) +
    scale_x_continuous(expand = expansion(mult = 0.15)) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.3))) +
    labs(x = axis(1), y = axis(2), title = title, subtitle = subtitle) +
    theme_figure()
}

# Dot area: -log10 of an FDR or p, capped at 4.
size_scale <- function(name, range = c(0.6, 3.6)) {
  scale_size(
    range = range, limits = c(0, 4), breaks = c(1, 1.3, 2, 4),
    labels = c("0.1", "0.05", "0.01", "≤ 1e-4"), name = name
  )
}
SIG_LABEL <- sprintf("FDR ≤ %s", ALPHA)

# Columns of a dot grid: keys named by their labels, in column blocks block (one, or one per key).
grid_columns <- function(keys, block) {
  tibble(
    key = unname(keys), label = names(keys), column_block = factor(block, unique(block))
  ) |>
    mutate(column = factor(key, key))
}

# Dot grid, HRvLR's dot_grid(): cells (column, column_block, row, block, shade, value, p, sig)
# under columns (from grid_columns()). Dot size is -log10 p (P or FDR, named by size_name), capped
# at 4. A black ring marks sig cells; the other dots keep a faint grey outline. chosen (block, key)
# boxes the column or columns that chose each row block; with a row column it boxes each run of
# neighbouring rows in the column that chose them. strip replaces the default strips, one colour
# per block. Row labels are markdown; row_labels = FALSE leaves them and the row strips to a
# side_grid() on the left.
dot_grid <- function(cells, columns, title, subtitle, fill_name, fill_limit, size_name,
                     chosen = NULL, sig_label = SIG_LABEL, strip = NULL, row_labels = TRUE) {
  cells <- mutate(cells, size = pmin(-log10(p), 4))
  col_blocks <- levels(droplevels(factor(cells$column_block)))
  row_blocks <- levels(droplevels(factor(cells$block)))
  columns <- mutate(columns, x = row_number(), .by = column_block)
  boxes <- if (NROW(chosen) && has_name(chosen, "row")) {
    # A block's y runs from 1 at its bottom row.
    rows <- distinct(cells, block, row) |>
      mutate(y = rank(as.integer(row)), .by = block)
    chosen |>
      inner_join(rows, by = c("block", "row")) |>
      inner_join(select(columns, key, column_block, x), by = "key") |>
      arrange(block, x, y) |>
      mutate(run = cumsum(c(1, diff(y) != 1)), .by = c(block, x)) |>
      summarise(
        xmin = x[1] - 0.44, xmax = x[1] + 0.44, ymin = min(y) - 0.5, ymax = max(y) + 0.5,
        .by = c(block, column_block, x, run)
      )
  } else if (NROW(chosen)) {
    columns |>
      inner_join(chosen, by = "key") |>
      arrange(block, column_block, x) |>
      mutate(run = cumsum(c(1, diff(x) != 1)), .by = c(block, column_block)) |>
      summarise(xmin = min(x) - 0.44, xmax = max(x) + 0.44, .by = c(block, column_block, run)) |>
      left_join(count(distinct(cells, block, row), block), by = "block") |>
      mutate(ymin = 0.5, ymax = n + 0.5)
  }
  boxes <- if (NROW(boxes)) {
    mutate(boxes,
      block = factor(block, row_blocks), column_block = factor(column_block, col_blocks)
    )
  }
  ggplot(cells, aes(column, row)) +
    geom_tile(aes(fill = I(shade)), width = 1, height = 0.88) +
    geom_point(aes(fill = value, size = size), shape = 21, colour = "grey55", stroke = 0.2) +
    geom_point(
      data = filter(cells, sig), aes(size = size, shape = sig_label),
      fill = NA, colour = "black", stroke = 0.55, show.legend = c(size = FALSE, shape = TRUE)
    ) +
    (if (NROW(boxes)) {
      geom_rect(
        data = boxes, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
        inherit.aes = FALSE, fill = NA, colour = "black", linewidth = 0.4
      )
    }) +
    ggh4x::facet_grid2(
      block ~ column_block,
      scales = "free", space = "free", switch = "y",
      strip = strip %||% block_strips(
        strong(col_blocks), if (row_labels) strong(row_blocks)
      )
    ) +
    scale_x_discrete(labels = set_names(as.character(columns$label), columns$key)) +
    scale_fill_change(fill_limit, fill_name) +
    size_scale(size_name) +
    scale_shape_manual(values = 21, name = NULL) +
    guides(
      size = guide_legend(override.aes = list(fill = "grey65")),
      shape = guide_legend(override.aes = list(size = 2.4))
    ) +
    labs(x = NULL, y = NULL, title = title, subtitle = subtitle) +
    theme_figure() +
    theme(
      panel.grid = element_blank(), strip.placement = "outside",
      axis.text.x = element_text(
        angle = 90, hjust = 1, vjust = 0.5, face = "bold", colour = "black"
      ),
      axis.text.y = if (row_labels) {
        ggtext::element_markdown(size = pt("dense"), colour = "grey10")
      } else {
        element_blank()
      },
      strip.text.y.left = if (!row_labels) element_blank(),
      axis.ticks = element_blank(),
      panel.spacing = unit(0.8, "mm"), legend.position = "right"
    )
}

# The two PAS columns left of a dot grid, in its row blocks, carrying its row labels and row
# strips: each row's fibre r (03_Enrichment's fibre_r, the within-group r of its leading-edge mean
# with the contractile fibre score) as a tile shaded by |r|, and, where rows has fdr_bc, the larger
# of its fgsea FDRs under models B and C (05_Sensitivity) as a dot sized and ringed as the grid's.
# rows holds row, block, shade, fibre_r and optionally fdr_bc; row_labels = FALSE leaves the labels
# and row strips to the grid beside it.
fibre_label <- \(r) minus_sign(str_replace(sprintf("%+.2f", r), "^([+-])0\\.", "\\1."))
side_grid <- function(rows, size_name = "FDR", row_labels = TRUE) {
  has_models <- has_name(rows, "fdr_bc")
  blocks <- c("Fibre r", if (has_models) "FDR B/C")
  row_blocks <- levels(droplevels(factor(rows$block)))
  cells <- cross_join(rows, tibble(column_block = factor(blocks, blocks))) |>
    mutate(column = column_block)
  fibre <- filter(cells, column_block == "Fibre r")
  models <- if (has_models) {
    filter(cells, column_block == "FDR B/C") |>
      mutate(size = pmin(-log10(fdr_bc), 4))
  }
  model_layers <- if (has_models) {
    list(
      geom_tile(aes(fill = I(shade)), data = models, width = 1, height = 0.88),
      geom_point(aes(size = size),
        data = models, shape = 21, fill = "grey70", colour = "grey55", stroke = 0.2
      ),
      geom_point(aes(size = size),
        data = filter(models, fdr_bc <= ALPHA), shape = 21, fill = NA, colour = "black",
        stroke = 0.55
      )
    )
  }
  ggplot(cells, aes(column, row)) +
    model_layers +
    geom_tile(aes(fill = abs(fibre_r)), data = fibre, width = 1, height = 0.88) +
    geom_text(
      aes(label = fibre_label(fibre_r), colour = I(if_else(abs(fibre_r) > 0.6, "white", "grey10"))),
      data = fibre, size = text_mm("dense")
    ) +
    ggh4x::facet_grid2(block ~ column_block,
      scales = "free", space = "free", switch = "y",
      strip = block_strips(strong(blocks), if (row_labels) strong(row_blocks))
    ) +
    scale_fill_gradient(
      low = "grey97", high = "grey25", limits = c(0, 1), breaks = c(0, 0.5, 1),
      name = "Absolute fibre r"
    ) +
    size_scale(size_name) +
    guides(size = "none") +
    labs(x = NULL, y = NULL) +
    theme_figure() +
    theme(
      panel.grid = element_blank(), strip.placement = "outside",
      axis.text.x = element_blank(), axis.ticks = element_blank(),
      axis.text.y = if (row_labels) {
        ggtext::element_markdown(size = pt("dense"), colour = "grey10")
      } else {
        element_blank()
      },
      strip.text.y.left = if (!row_labels) element_blank(),
      panel.spacing = unit(0.8, "mm"), legend.position = "right",
      plot.margin = margin(1.5, 0, 0, 1.5)
    )
}

# One dot column right of a dot grid, in its row blocks: the mouse-level test of each row's set at
# the test that chose it (rows$score_p, the set's singscore tested across mice in 01_Fit, which
# permutes no genes), sized as the grid's dots and ringed at p <= ALPHA.
score_dots <- function(rows, header = "Mouse p") {
  cells <- mutate(rows, header = header, size = pmin(-log10(score_p), 4))
  ggplot(cells, aes(header, row)) +
    geom_tile(aes(fill = I(shade)), width = 1, height = 0.88) +
    geom_point(aes(size = size), shape = 21, fill = "grey70", colour = "grey55", stroke = 0.2) +
    geom_point(aes(size = size),
      data = filter(cells, score_p <= ALPHA), shape = 21, fill = NA, colour = "black",
      stroke = 0.55
    ) +
    ggh4x::facet_grid2(block ~ header,
      scales = "free", space = "free", strip = block_strips(strong(header))
    ) +
    size_scale("p") +
    guides(size = "none") +
    labs(x = NULL, y = NULL) +
    theme_figure() +
    theme(
      panel.grid = element_blank(), strip.placement = "outside", strip.text.y = element_blank(),
      axis.text = element_blank(), axis.ticks = element_blank(),
      panel.spacing = unit(0.8, "mm"), plot.margin = margin(1.5, 0, 0, 1.5)
    )
}

# Sets per column under a dot grid, HRvLR's set_count_bars(), rising above zero and falling below,
# stacked by database: counts has column, column_block, up, database and value (signed). Every
# column gets a total, zero included, so empty columns keep their place; all column blocks share
# one y scale, which limits fixes when two panels must share it. ... goes to the database fill
# scale, nrow and ncol to its key; angled turns the column labels upright.
set_count_bars <- function(counts, columns, y_lab, ..., nrow = NULL, ncol = NULL, angled = FALSE,
                           expand = 0.24, limits = NULL) {
  totals <- columns |>
    select(column, column_block) |>
    expand_grid(up = c(TRUE, FALSE)) |>
    left_join(summarise(counts, value = sum(value), .by = c(column, up)), by = c("column", "up")) |>
    mutate(value = coalesce(value, 0L))
  x_text <- if (angled) {
    element_text(face = "bold", colour = "black", angle = 90, hjust = 1, vjust = 0.5)
  } else {
    element_text(face = "bold", colour = "black", size = pt("body"))
  }
  ggplot(counts, aes(column, value)) +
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
      labels = abs, breaks = scales::breaks_pretty(4), expand = expansion(mult = expand),
      limits = limits
    ) +
    scale_fill_manual(values = DATABASE_COLOURS, name = "Database", drop = TRUE, ...) +
    guides(fill = guide_legend(nrow = nrow, ncol = ncol)) +
    labs(x = NULL, y = y_lab) +
    theme_figure() +
    theme_key() +
    theme(
      strip.text = element_blank(), panel.grid.major.x = element_blank(),
      panel.spacing = unit(0.8, "mm"), axis.ticks.x = element_blank(), axis.text.x = x_text,
      axis.title.y = ggtext::element_markdown(size = pt("dense"), lineheight = 1.1)
    )
}

# Bars beside a dot grid, in its row blocks, HRvLR's share_bars(): each row's share (0 to 1)
# filled in colour inside a grey outline to 100%, with label beyond the outline, under header in
# a strip like the side grid's.
share_bars <- function(d, header) {
  ggplot(mutate(d, header = header), aes(share, row)) +
    geom_col(aes(x = 1), fill = NA, colour = "grey60", linewidth = 0.25, width = 0.62) +
    geom_col(aes(fill = I(colour)), width = 0.62) +
    geom_text(aes(x = 1.04, label = label), hjust = 0, size = text_mm("dense"), colour = "grey15") +
    ggh4x::facet_grid2(block ~ header,
      scales = "free_y", space = "free_y", strip = block_strips(strong(header))
    ) +
    scale_x_continuous(
      limits = c(0, 1.9), breaks = c(0, 0.5, 1), labels = c("0", "50", "100"), expand = c(0, 0)
    ) +
    labs(x = NULL, y = NULL) +
    theme_figure() +
    theme(
      axis.text.y = element_blank(), axis.ticks.y = element_blank(),
      strip.text.y = element_blank(), strip.placement = "outside", panel.grid = element_blank(),
      panel.spacing = unit(0.8, "mm"), plot.margin = margin(1.5, 2, 0, 0)
    )
}
# The leading-edge share of the test that chose each row, labelled count over set size. rows needs
# row, block, leading_edge (genes joined by ";") and size.
edge_bars <- function(rows) {
  mutate(rows,
    n = lengths(str_split(leading_edge, ";")), share = n / size,
    colour = light(strong(block), 0.35), label = sprintf("%d/%d", n, size)
  ) |>
    share_bars("Leading edge")
}

# The columns the contrast and trait grids share, for the sets in terms: the fgsea result in each
# contrast, then the association fgsea at each trait in females and in males, one row per cell in
# column order. column, column_block and label are the grid's columns; fdr is BH.
contrast_trait_cells <- function(enr, terms) {
  contrasts <- enr$results |>
    filter(term %in% terms) |>
    transmute(
      column_block = "Contrast", column = contrast, label = CONTRAST_NAMES[contrast], contrast,
      term, collection, universe, NES, p, fdr = padj, shown
    )
  traits <- enr$association_fgsea |>
    filter(term %in% terms) |>
    transmute(
      column_block = TRAIT_BLOCKS[sex],
      column = paste(sex, phenotype), label = TRAIT_SHORT[phenotype], sex, phenotype, term,
      collection, universe, NES, p = fgsea_p, fdr = fgsea_fdr, shown
    )
  bind_rows(contrasts, traits) |>
    arrange(
      factor(column_block, COLUMN_BLOCKS), match(contrast, COMPARISON_CONTRASTS),
      match(phenotype, names(TRAIT_SHORT))
    ) |>
    relocate(sex, phenotype, .after = contrast)
}
# Those cells' columns, for dot_grid() and set_count_bars().
contrast_trait_columns <- function(cells) {
  columns <- distinct(cells, column, column_block, label)
  grid_columns(set_names(columns$column, columns$label), columns$column_block)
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

# Figure 1's rows. A contrast shows its fgsea sets at FDR <= 0.05, one per group of sets sharing
# their leading edges (03_Enrichment). Each contrast block lists, HRvLR's way, the per_direction
# shown full-proteome sets with the smallest FDR (then p) in each direction, a set listed once,
# sorted by NES. The last block lists the mitocarta MitoCarta sets with the smallest p in a
# contrast that shows them, grouped by that contrast. Each row carries the test that chose it
# (with its leading edge and set size), the mouse-level p of its singscore there, its fibre r and
# its FDR under models B and C.
contrast_rows <- function(enr, sens, per_direction = 5, mitocarta = 6) {
  shown <- filter(enr$results, shown, contrast %in% COMPARISON_CONTRASTS)
  full <- shown |>
    filter(universe == "full") |>
    arrange(match(contrast, COMPARISON_CONTRASTS), desc(direction), padj, p) |>
    mutate(block = paste(contrast, direction), block = factor(block, unique(block))) |>
    list_once(per_direction) |>
    mutate(block = CONTRAST_NAMES[contrast])
  mito <- shown |>
    filter(universe == "mito") |>
    slice_min(p, n = 1, by = term, with_ties = FALSE) |>
    slice_min(p, n = mitocarta, with_ties = FALSE) |>
    mutate(block = "MitoCarta")
  fibre <- enr$fibre_r |>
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
    left_join(
      select(sens$set_fdr, term, contrast, universe, fdr_B, fdr_C),
      by = c("term", "contrast", "universe")
    ) |>
    mutate(
      key = contrast, code = unname(CONTRAST_NAMES[contrast]), fibre_r = r,
      fdr_bc = pmax(fdr_B, fdr_C), label = short_name(term), row = set_label(term),
      shade = row_shade(block), tone = strong(block)
    )
  stopifnot(!anyNA(select(rows, contrast, score_p, r, fdr_B, fdr_C)), !anyDuplicated(rows$row))
  mutate(rows, row = factor(row, rev(row)))
}

# The rows the protein heatmap draws: the Figure 1 panel A rows confirmed at the mouse level, the
# ringed dots of its mouse-level column.
confirmed_rows <- \(rows) filter(rows, score_p <= ALPHA)

# Figure 2's rows (and, with skip empty, Supplementary Figure 3's): the sets each trait shows
# within each sex (fgsea on the association t, FDR <= 0.05, one per group of overlapping sets),
# per trait the first per_sex a sex shows, female then male, by FDR then p; sets in skip and sets
# listed earlier are passed over. Each row carries the test that chose it (with its leading edge
# and set size) and its fibre r there; models B and C were not fitted for traits.
trait_rows <- function(enr, per_sex, skip = character()) {
  assoc <- enr$association_fgsea |>
    mutate(trait = factor(TRAIT_SHORT[phenotype], TRAIT_SHORT))
  rows <- assoc |>
    filter(shown, !term %in% skip) |>
    arrange(trait, sex, fgsea_fdr, fgsea_p) |>
    mutate(block = factor(paste(trait, sex), unique(paste(trait, sex)))) |>
    list_once(per_sex) |>
    transmute(
      block = trait, term, collection, sex, phenotype, universe, NES, padj = fgsea_fdr, size,
      leading_edge, score_p, key = paste(sex, phenotype),
      code = paste(TRAIT_SHORT[phenotype], names(SEX_NAMES)[match(sex, SEX_NAMES)])
    ) |>
    left_join(
      enr$fibre_r |>
        filter(test == "phenotype") |>
        select(term, sex, phenotype, universe, r, p_fibre = p),
      by = c("term", "sex", "phenotype", "universe")
    ) |>
    mutate(
      fibre_r = r, label = short_name(term), row = set_label(term), shade = row_shade(block),
      tone = strong(block)
    )
  stopifnot(!anyNA(select(rows, r, score_p)), !anyDuplicated(rows$row))
  mutate(rows, row = factor(row, rev(row)))
}

# The contrast and trait grid of Figures 1 and 2 and Supplementary Figure 3 for rows: every row
# in every column of the column blocks asked for, its NES and FDR, ringed at FDR <= 0.05 and boxed
# in the column that chose it.
contrast_trait_grid <- function(enr, rows, title, subtitle, blocks = COLUMN_BLOCKS, ...) {
  cells <- contrast_trait_cells(enr, rows$term) |>
    filter(column_block %in% blocks) |>
    inner_join(select(rows, term, row, block, shade), by = "term") |>
    arrange(block, match(term, rows$term))
  columns <- contrast_trait_columns(cells)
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

# Significant sets in each column of the contrast and trait grids (contrast_trait_cells()), by
# direction and database: all at FDR <= ALPHA, and the distinct ones (one per group of sets sharing
# a leading edge) that the count bars draw.
column_counts <- function(enr) {
  contrast_trait_cells(enr, union(enr$results$term, enr$association_fgsea$term)) |>
    filter(fdr <= ALPHA) |>
    mutate(direction = if_else(NES > 0, "up", "down")) |>
    summarise(
      distinct_fdr_le_0.05 = sum(shown), all_fdr_le_0.05 = n(),
      .by = c(column_block, column, label, contrast, sex, phenotype, direction, collection)
    )
}

# The count bars under a contrast or trait grid of Figure 1: the distinct sets at FDR <= ALPHA in
# each of the grid's columns, by direction and database, on the y range of every column of
# column_counts(), so the panels' bars share one scale.
column_count_bars <- function(counts, columns) {
  bars <- counts |>
    filter(distinct_fdr_le_0.05 > 0) |>
    mutate(up = direction == "up", value = if_else(up, 1L, -1L) * distinct_fdr_le_0.05)
  totals <- summarise(bars, value = sum(value), .by = c(column, up))
  bars |>
    semi_join(columns, by = c(column = "key")) |>
    transmute(
      column = factor(column, columns$key),
      column_block = factor(column_block, levels(columns$column_block)), up,
      database = factor(collection, names(DATABASE_COLOURS)), value
    ) |>
    set_count_bars(
      columns, sprintf("Sets, FDR ≤ %s<br>down · up", ALPHA),
      nrow = 2, angled = TRUE, limits = range(0, totals$value)
    ) +
    theme(plot.margin = margin(0, 1.5, 1.5, 1.5))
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

# The leading-edge heatmaps' colours, sizes and type: HRvLR's leading-edge pages at 5.6 pt, gene
# names in italics, cells parted by white 0.3 lines on the PiYG scale.
LE_VALUE_COLOURS <- \(clip) {
  circlize::colorRamp2(
    seq(-clip, clip, length.out = 7),
    c("#C51B7D", "#E9A3C9", "#FDE0EF", "#F7F7F7", "#E6F5D0", "#A1D76A", "#4D9221")
  )
}
LE_FIBRE_COLOURS <- circlize::colorRamp2(c(-1.8, 0, 1.8), c("white", "grey60", "grey10"))
LE_FIBRE_R_COLOURS <- circlize::colorRamp2(c(0, 1), c("grey97", "grey25"))
LE_MITO_COLOURS <- \(mice) circlize::colorRamp2(range(mice$mito_share), c("#F3EADF", "#7F5A2A"))
LE_TRAIT_COLOURS <- circlize::colorRamp2(c(-1.8, 0, 1.8), c("white", "#80CDC1", "#01665E"))
LE_CLIP <- 1.5
LE_MAX_PROTEINS <- 8
LE_SLICE_GAP_MM <- 0.9
# The group bar, and the fibre, MitoCarta and trait bars twice its height so their shades read.
LE_ANNOTATION_MM <- c(1.6, 3.2, 3.2)
LE_TRAIT_MM <- 3.2
# Column titles, the annotation bars and the mouse numbers, without trait bars.
LE_HEADER_MM <- 15
le_header_mm <- \(traits) LE_HEADER_MM + length(traits) * (LE_TRAIT_MM + 0.4)
le_gp <- \(level, ...) grid::gpar(fontsize = pt(level), fontfamily = "Helvetica", ...)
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

# Leading-edge heatmap: one slice per set (sets holds term, key, universe, leading_edge, code,
# NES, padj, block and tone, in display order), its proteins' log2 abundance minus their mean over
# the own sex's vehicle mice (clipped at LE_CLIP), columns split by group and ordered by mouse
# number, a dot where the protein was not detected in that mouse, and a strip beside each protein
# shaded by its absolute fibre r. data is heatmap_data(); traits (phenotypes) add one top bar
# each, the trait's z within sex.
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
      "%s\n%s  NES %.2f  FDR %s", str_wrap(short_name(term), 30), code, NES,
      map_chr(signif(padj, 1), \(x) format(x, scientific = x < 1e-4))
    )) |>
    deframe()
  ComplexHeatmap::Heatmap(pmin(pmax(values, -LE_CLIP), LE_CLIP),
    col = LE_VALUE_COLOURS(LE_CLIP), show_heatmap_legend = FALSE,
    cluster_rows = TRUE, cluster_row_slices = FALSE, show_row_dend = FALSE,
    cluster_columns = FALSE,
    row_split = factor(titles[proteins$term], titles),
    row_title_rot = 0, row_title_gp = le_gp("dense", fontface = "bold"),
    row_gap = unit(LE_SLICE_GAP_MM, "mm"),
    row_labels = proteins$gene, row_names_gp = le_gp("dense", fontface = "italic", col = "grey10"),
    column_split = factor(mice$group, FIGURE_GROUPS),
    column_title = GROUP_LABELS[FIGURE_GROUPS],
    column_title_gp = le_gp("dense", fontface = "bold"), column_gap = unit(0.7, "mm"),
    column_labels = str_sub(mice$sample_id, -1), column_names_gp = le_gp("dense"),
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
      annotation_name_gp = le_gp("dense"), annotation_name_side = "left",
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
    rect_gp = grid::gpar(col = "white", lwd = 0.3 * .pt),
    width = unit(nrow(mice) * column_mm, "mm"), height = unit(nrow(values) * row_mm, "mm")
  )
}

# The leading-edge heatmap's keys in one horizontal row, in the figure theme's key type; strips
# (block, tone) keys the left strip, and the trait key is drawn when the heatmap has trait bars.
leading_edge_legends <- function(mice, strips, traits = character(), width_mm = 178) {
  title_gp <- le_gp("label", fontface = "bold", col = "grey20")
  key <- \(col, title, at) {
    ComplexHeatmap::Legend(
      col_fun = col, title = title, at = at, direction = "horizontal",
      title_gp = title_gp, labels_gp = le_gp("body"),
      legend_width = unit(16, "mm"), grid_height = unit(2.6, "mm"), title_position = "topleft"
    )
  }
  keys <- compact(list(
    key(LE_VALUE_COLOURS(LE_CLIP), "log2 vs own-sex VEH", c(-LE_CLIP, 0, LE_CLIP)),
    key(LE_FIBRE_COLOURS, "Fibre score (z)", c(-1.8, 0, 1.8)),
    key(LE_MITO_COLOURS(mice), "MitoCarta share (%)", round(range(mice$mito_share))),
    if (length(traits)) key(LE_TRAIT_COLOURS, "Trait (z)", c(-1.8, 0, 1.8)),
    key(LE_FIBRE_R_COLOURS, "Protein absolute fibre r", c(0, 0.5, 1)),
    ComplexHeatmap::Legend(
      labels = as.character(strips$block), title = "Left strip",
      legend_gp = grid::gpar(fill = strips$tone), title_gp = title_gp, labels_gp = le_gp("body"),
      nrow = 1, grid_height = unit(2.6, "mm"), grid_width = unit(3.5, "mm"),
      title_position = "topleft"
    ),
    ComplexHeatmap::Legend(
      labels = "not detected", graphics = list(\(x, y, w, h) le_undetected(x, y, 1)),
      labels_gp = le_gp("body")
    )
  ))
  ComplexHeatmap::packLegend(
    list = keys, direction = "horizontal", column_gap = unit(4, "mm"), row_gap = unit(1.5, "mm"),
    max_width = unit(width_mm, "mm")
  )
}

# A title row in the panel style, for a panel drawn outside ggplot, so letter_titles() can letter
# it; its panel is a sliver, so the title and subtitle take TITLE_ROW_MM above it.
title_row <- function(title, subtitle = NULL) {
  ggplot() +
    labs(title = title, subtitle = subtitle) +
    theme_figure() +
    theme(panel.border = element_blank(), plot.margin = margin(1.5, 3, 0, 1.5))
}
TITLE_ROW_MM <- 13

# Sets as leading-edge heatmaps in `columns` side-by-side columns of slices (split where the
# columns' heights balance), the keys below, width_mm wide, with trait bars for traits, under a
# title row (title_row()). Returns the plot and its height.
leading_edge_panel <- function(sets, data, width_mm, title, subtitle = NULL, columns = 1,
                               row_mm = 1.95, column_mm = 2.45, traits = character()) {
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
  # The keys wrap onto a second row when they outgrow the width.
  keys <- leading_edge_legends(data$mice, distinct(sets, block, tone), traits, width_mm)
  key_mm <- mm_of(\() grid::convertHeight(grid::grobHeight(keys@grob), "mm", TRUE)) + 3
  legend_grob <- grid::grid.grabExpr(
    ComplexHeatmap::draw(keys),
    width = unit(width_mm, "mm"), height = unit(key_mm, "mm")
  )
  body <- wrap_plots(map(parts, \(i) wrap_elements(full = column_grob(i))), nrow = 1)
  list(
    # A spacer takes whatever the page has below, so the heatmaps keep their size from the top.
    plot = wrap_plots(
      title_row(title, subtitle), body, wrap_elements(full = legend_grob), plot_spacer(),
      ncol = 1, heights = unit(c(0.1, body_mm, key_mm, 1), c("mm", "mm", "mm", "null"))
    ),
    # Each wrapped grob keeps patchwork's 5.5 pt margins above and below it.
    height_mm = TITLE_ROW_MM + body_mm + key_mm + 3 * 11 / .pt + 2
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
# file without its S<m>_ prefix (A_pathways, B_phenotype_pca). A panel script returns list(plot,
# data) and may add more; run_panels() adds holds, the script's comment header as one line, for
# the figure's table. The composite letters the panels with letter_titles().
run_panels <- function(name) {
  at <- figure_paths(name)
  files <- list.files(at$panels, paste0("^", at$prefix, "[A-Z]_.+[.]R$"), full.names = TRUE)
  stopifnot(length(files) > 0)
  names(files) <- str_remove(basename(files), paste0("^", at$prefix)) |> str_remove("[.]R$")
  imap(files, \(file, p) {
    panel <- source(file, local = new.env())$value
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

# Supplementary and exploratory figure pages, HRvLR's caption_page(): A4, 16 mm margins, the
# figure at its saved size from the top margin and its 8 pt legend fixed to the bottom margin, in
# the 178 mm column. page_height() is the height that fills the page above the legend. A figure
# too large for the column gets a proportionally larger A4-shaped page, so the figure is never
# drawn smaller. Further pages of a multi-page figure share the page size, without the legend
# unless legend holds one caption per page.
# legend_of() is the filled legend (figure_legend()) as markdown, its label in bold.
legend_of <- function(name, values = list()) {
  str_replace(figure_legend(name, values), "^([^.]+\\.)", "**\\1**")
}
# The legend as one caption per page, split before each regular expression in at; pages gives
# each part's page count, and a part's later pages are captioned as continued.
page_legends <- function(name, at = character(), pages = rep(1, length(at) + 1),
                         values = list()) {
  legend <- legend_of(name, values)
  starts <- c(1, if (length(at)) gregexpr(paste(at, collapse = "|"), legend, perl = TRUE)[[1]])
  stopifnot(length(starts) == length(pages))
  parts <- str_trim(str_sub(legend, starts, c(starts[-1] - 1, -1)))
  label <- str_replace_all(name, "_", " ")
  part <- rep(seq_along(parts), pages)
  page <- seq_along(part)
  first <- !duplicated(part)
  continued <- if_else(
    str_detect(parts, "^\\(\\w\\)"), sprintf("(%s) continued.", str_sub(parts, 2, 2)), "Continued."
  )
  if_else(
    page == 1, parts[1],
    sprintf("**%s, page %d.** %s", label, page, if_else(first, parts[part], continued[part]))
  )
}
legend_box <- function(legend, k = 1) {
  gridtext::textbox_grob(legend,
    x = unit(16 * k, "mm"), y = unit(16 * k, "mm"), hjust = 0, vjust = 0,
    width = unit(178 * k, "mm"),
    gp = grid::gpar(fontsize = 8 * k, fontfamily = "Helvetica", lineheight = 1.25)
  )
}
page_height <- function(legend) {
  tallest <- mm_of(\() {
    max(map_dbl(legend, \(l) {
      grid::convertHeight(grid::grobHeight(legend_box(l)), "mm", valueOnly = TRUE)
    }))
  })
  297 - 32 - tallest - 6
}
caption_page <- function(pages, path, legend, width, height) {
  k <- max(1, width / 178, height / page_height(legend))
  grDevices::cairo_pdf(path, width = 210 * k / 25.4, height = 297 * k / 25.4, onefile = TRUE)
  on.exit(grDevices::dev.off())
  for (i in seq_along(pages)) {
    if (i > 1) grid::grid.newpage()
    grid::pushViewport(grid::viewport(
      y = unit(1, "npc") - unit(16 * k, "mm"), width = unit(width, "mm"),
      height = unit(height, "mm"), just = "top"
    ))
    print(pages[[i]], newpage = FALSE)
    grid::popViewport()
    if (i <= length(legend)) grid::grid.draw(legend_box(legend[[i]], k))
  }
}

# A figure at its printed size, HRvLR's save_figure(): a 300 dpi PNG per page in b_reports/,
# numbered _page1, _page2 and on when there are several, and a cairo PDF, which carries Π, ≤ and
# the markers. A main figure, 180 to 240 mm wide, goes to Manuscript/Main_Figures as PDF and PNG.
# Supplementary and exploratory figures are written as captioned A4 pages by caption_page, with
# legend as one caption per page or the whole filled legend; supplementary ones also go to
# Manuscript/Supplementary_Figures as PDF.
save_figure <- function(plot, name, width, height, legend = NULL) {
  at <- figure_paths(name)
  if (at$kind == "main") stopifnot(width >= 180, width <= 240)
  dir.create(at$reports, recursive = TRUE, showWarnings = FALSE)
  pages <- if (inherits(plot, "ggplot")) list(plot) else plot
  png <- paste0(name, if (length(pages) > 1) sprintf("_page%d", seq_along(pages)), ".png")
  # Pages from an earlier, longer render would otherwise linger.
  unlink(list.files(at$reports, paste0("^", name, "(_page\\d+)?[.]png$"), full.names = TRUE))
  walk2(pages, png, \(p, f) {
    ggsave(file.path(at$reports, f), p,
      width = width, height = height, units = "mm", dpi = 300, device = ragg::agg_png,
      bg = "white"
    )
  })
  pdf <- file.path(at$reports, paste0(name, ".pdf"))
  if (at$kind == "main") {
    ggsave(pdf, pages[[1]],
      width = width, height = height, units = "mm", device = grDevices::cairo_pdf, bg = "white"
    )
    to_manuscript(c(pdf, file.path(at$reports, png)), "Main_Figures")
  } else {
    caption_page(pages, pdf, legend %||% legend_of(name), width, height)
    if (at$kind == "supp") to_manuscript(pdf, "Supplementary_Figures")
  }
}
