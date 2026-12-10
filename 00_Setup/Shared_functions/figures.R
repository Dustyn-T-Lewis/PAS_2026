# Figure style, ported from HRvLR's 00_Setup/R/theme.R: one type scale, one theme, coloured block
# strips, the dot grid with its count bars, the leading-edge heatmaps, panel letters written into
# the titles, and supplementary pages captioned on A4. Every figure and panel script sources this
# file, which sources helpers.R; a composite that writes a table also sources tables.R.

source(here::here("00_Setup", "Shared_functions", "helpers.R"))
library(ggplot2)
library(patchwork)

SEX_COLOURS <- c(Female = "#D55E00", Male = "#0072B2")
# Every figure names groups, contrasts and traits by these codes; Supplementary Figure 1E spells
# them out.
GROUP_LABELS <- c(VEH_F = "F VEH", PAS_F = "F PAS", VEH_M = "M VEH", PAS_M = "M PAS")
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
# Each contrast's colour, as the design image draws it.
CONTRAST_COLOURS <- c(
  PAS_vs_VEH_female = "#D55E00", PAS_vs_VEH_male = "#0072B2", treatment_by_sex = "#7B3294"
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
  `Fibre r` = "grey45"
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
letter_titles <- function(plots) {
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
  map2(plots, LETTERS[seq_along(plots)], add)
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
  database <- set_database(set)
  paste0(
    name,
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
# at 4. A black ring marks sig cells; the other dots keep a faint grey outline. chosen (block, key
# and row) boxes each run of neighbouring rows in the column that chose them. strip replaces the
# default strips, one colour per block. Row labels are markdown.
dot_grid <- function(cells, columns, title, subtitle, fill_name, fill_limit, size_name,
                     chosen = NULL, strip = NULL) {
  cells <- mutate(cells, size = pmin(-log10(p), 4))
  col_blocks <- levels(droplevels(factor(cells$column_block)))
  row_blocks <- levels(droplevels(factor(cells$block)))
  columns <- mutate(columns, x = row_number(), .by = column_block)
  boxes <- if (NROW(chosen)) {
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
      data = filter(cells, sig), aes(size = size, shape = SIG_LABEL),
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
      strip = strip %||% block_strips(strong(col_blocks), strong(row_blocks))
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
      axis.text.y = ggtext::element_markdown(size = pt("dense"), colour = "grey10", face = "bold"),
      axis.ticks = element_blank(), panel.spacing = unit(0.8, "mm"), legend.position = "right"
    )
}



# Grid text in the figure type scale, for ComplexHeatmap's *_gp arguments.
le_gp <- \(level, ...) grid::gpar(fontsize = pt(level), fontfamily = "Helvetica", ...)

# Where a figure lives, by its name: Figure_N and its one supplement, Supplementary_Figure_N,
# under 03_Figures/Figure_N (the supplement's script, panels and reports in supp/); any other name
# under 04_Exploratory/<name>. A main figure and its supplement share Supplementary_Table_N.
figure_paths <- function(name) {
  supp <- str_starts(name, "Supplementary_")
  paper <- supp || str_starts(name, "Figure_")
  number <- str_extract(name, "\\d+$")
  home <- if (paper) here("03_Figures", paste0("Figure_", number)) else here("04_Exploratory", name)
  within <- \(folder) if (supp) file.path(home, folder, "supp") else file.path(home, folder)
  table <- if (paper) paste0("Supplementary_Table_", number) else paste0(name, "_Table")
  legends <- c(main = "figure_legends.txt", supp = "supplementary_legends.txt")
  kind <- if (supp) "supp" else if (paper) "main" else "exploratory"
  list(
    kind = kind,
    script = file.path(within("a_script"), paste0(name, ".R")),
    panels = file.path(within("a_script"), "panels"),
    reports = within("b_reports"),
    table = file.path(home, "c_data", paste0(table, ".xlsx")),
    sheet_prefix = if (supp) "S_" else "",
    legends = if (paper) {
      here("03_Figures", legends[[kind]])
    } else {
      here("04_Exploratory", "exploratory_legends.txt")
    }
  )
}

# Every run copies the paper's figures, tables and legends to Manuscript/<folder>; the
# exploratory figures stay out.
to_manuscript <- function(files, folder) {
  out <- here("Manuscript", folder)
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  stopifnot(all(file.copy(files, out, overwrite = TRUE)))
}

# A figure's panel scripts (panels/<letter>_<what>.R), each run in its own environment and named
# by its file (A_pathways). A panel script returns list(plot, data) and may add more;
# run_panels() adds holds, the script's comment header as one line, for the figure's table. The
# composite letters the panels with letter_titles().
run_panels <- function(name) {
  files <- list.files(figure_paths(name)$panels, "^[A-Z]_.+[.]R$", full.names = TRUE)
  stopifnot(length(files) > 0)
  names(files) <- str_remove(basename(files), "[.]R$")
  map(files, \(file) {
    panel <- source(file, local = new.env())$value
    lines <- readLines(file)
    header <- lines[seq_len(which.min(str_starts(lines, "#")) - 1)]
    panel$holds <- str_squish(paste(str_remove(header, "^# ?"), collapse = " ")) |>
      str_replace_all(c("<=" = "≤", ">=" = "≥"))
    panel
  })
}

# A main figure's supplement, its script run in its own environment: the supplement's panels,
# named by the supplement, for the main figure's table.
run_supplement <- function(name) {
  supplement <- paste0("Supplementary_", name)
  set_names(list(source(figure_paths(supplement)$script, local = new.env())$value), supplement)
}

# Figure legends: written once, one paragraph per figure opening "<Name>. Title.", panels (A), (B)
# ... lettered on across its pages: the main figures' in 03_Figures/figure_legends.txt, the
# supplements' in 03_Figures/supplementary_legends.txt and the exploratory ones' in
# 04_Exploratory/exploratory_legends.txt. A number that follows the data is written {name} and
# filled from values; one with no value stops the build. A paper figure's filled legend also
# replaces its paragraph in the Manuscript/ copy of its legends file.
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
    at_copy <- if (any(is_this(paragraphs))) which(is_this(paragraphs)) else length(paragraphs) + 1
    paragraphs[at_copy] <- legend
    writeLines(paste(paragraphs, collapse = "\n\n"), copy)
  }
  invisible(legend)
}

# Supplementary and exploratory pages are A4 with 16 mm margins: the figure in the 178 mm column
# from the top margin, its 8 pt legend fixed to the bottom margin.
# legend_of() is the filled legend as markdown, its label in bold. page_legends() cuts it into
# one caption per page, before each regular expression in at; part says which piece each page
# carries, so a piece can caption several pages. page_height() is the height left above the
# tallest caption, which every page of the figure is drawn at.
legend_of <- function(name, values = list()) {
  str_replace(figure_legend(name, values), "^([^.]+\\.)", "**\\1**")
}
page_legends <- function(name, at, values = list(), part = seq_len(length(at) + 1)) {
  legend <- legend_of(name, values)
  starts <- c(1, gregexpr(paste(at, collapse = "|"), legend, perl = TRUE)[[1]])
  stopifnot(length(starts) == length(at) + 1)
  pieces <- str_trim(str_sub(legend, starts, c(starts[-1] - 1, -1)))
  page <- seq_along(part)
  if_else(
    page == 1, pieces[1],
    sprintf("**%s, page %d.** %s", str_replace_all(name, "_", " "), page, pieces[part])
  )
}
PAGE_MM <- c(width = 210, height = 297, margin = 16, column = 178)
legend_box <- function(legend) {
  gridtext::textbox_grob(legend,
    x = unit(PAGE_MM[["margin"]], "mm"), y = unit(PAGE_MM[["margin"]], "mm"), hjust = 0,
    vjust = 0, width = unit(PAGE_MM[["column"]], "mm"),
    gp = grid::gpar(fontsize = 8, fontfamily = "Helvetica", lineheight = 1.25)
  )
}
page_height <- function(legend) {
  tallest <- mm_of(\() {
    max(map_dbl(legend, \(l) {
      grid::convertHeight(grid::grobHeight(legend_box(l)), "mm", valueOnly = TRUE)
    }))
  })
  PAGE_MM[["height"]] - 2 * PAGE_MM[["margin"]] - tallest - 6
}
caption_pages <- function(pages, path, legend, height) {
  grDevices::cairo_pdf(path, PAGE_MM[["width"]] / 25.4, PAGE_MM[["height"]] / 25.4, onefile = TRUE)
  on.exit(grDevices::dev.off())
  for (i in seq_along(pages)) {
    if (i > 1) grid::grid.newpage()
    grid::pushViewport(grid::viewport(
      y = unit(1, "npc") - unit(PAGE_MM[["margin"]], "mm"), just = "top",
      width = unit(PAGE_MM[["column"]], "mm"), height = unit(height, "mm")
    ))
    print(pages[[i]], newpage = FALSE)
    grid::popViewport()
    grid::grid.draw(legend_box(legend[[i]]))
  }
}

# A figure at its printed size: a 300 dpi PNG per page in b_reports/, numbered _page1, _page2 and
# on when there are several, and a cairo PDF, which carries Π, ≤ and the markers. A main figure
# goes to Manuscript/Main_Figures as PDF and PNG. A supplementary or exploratory figure is one
# PDF of captioned A4 pages, legend holding one caption per page; a supplement's PDF is also
# copied to the Supplementary_Figures folder of Manuscript.
save_figure <- function(plot, name, width, height, legend = NULL) {
  at <- figure_paths(name)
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
    stopifnot(width == PAGE_MM[["column"]], length(legend) == length(pages))
    caption_pages(pages, pdf, legend, height)
    if (at$kind == "supp") to_manuscript(pdf, "Supplementary_Figures")
  }
}
