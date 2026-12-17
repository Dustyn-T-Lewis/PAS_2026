# What more than one figure uses: the style (HRvLR's type scale, theme and block strips), set names,
# the dot grid, panel letters, and where figures live and how they are saved. Sources helpers.R.

source(here::here("00_Setup", "Shared_functions", "helpers.R"))
library(ggplot2)
library(patchwork)

SEX_COLOURS <- set_names(GROUP_COLOURS[c("PAS_F", "PAS_M")], c("Female", "Male"))
GROUP_LABELS <- c(VEH_F = "F VEH", PAS_F = "F PAS", VEH_M = "M VEH", PAS_M = "M PAS")
TRAIT_SHORT <- c(
  csa_mean = "CSA", capillary_density = "Capillaries", satellite_cells_per_fiber = "Sat. cells",
  conductance_sol_pyr = "Sol. pyr", conductance_pla_pyr = "Pla. pyr",
  conductance_sol_oct = "Sol. oct"
)
CONTRAST_SHORT <- c(PAS_vs_VEH_female = "F", PAS_vs_VEH_male = "M", treatment_by_sex = "T×S")
# Each contrast's colour: a sex's PAS colour, purple for the interaction.
CONTRAST_COLOURS <- c(
  set_names(SEX_COLOURS, SEX_CONTRASTS),
  treatment_by_sex = "#7B3294"
)
# HRvLR's database colours, with MitoCarta in a brown away from the up and down green and magenta.
DATABASE_COLOURS <- c(
  "GO:BP" = "#45A08F", Reactome = "#2E2A85", Hallmark = "#E6CF7E", KEGG = "#8FCBEA",
  MitoCarta = "#997700"
)
# The two models 05_Sensitivity reruns the gene set analysis under.
MODEL_NAMES <- c(
  main = "Main model: groups + sv1", composition = "Main model + MitoCarta and contractile shares"
)
# The column blocks of the contrast and trait grids.
COLUMN_BLOCKS <- c("Contrast", "Female traits", "Male traits")
TRAIT_BLOCKS <- set_names(COLUMN_BLOCKS[2:3], SEX_NAMES)

# Strip and band colours by block name: contrasts, column blocks, sexes, traits (HRvLR's phenotype
# tones: teal for histology, brown and grey for conductance) and the other row blocks.
panel_colours <- c(
  set_names(CONTRAST_COLOURS[names(CONTRAST_SHORT)], CONTRAST_SHORT),
  `Treatment × sex` = CONTRAST_COLOURS[["treatment_by_sex"]],
  Contrast = "#5B6770", set_names(SEX_COLOURS, TRAIT_BLOCKS), SEX_COLOURS,
  CSA = "#4D7C8A", Capillaries = "#35978F", `Sat. cells` = "#01665E", `Sol. pyr` = "#7F5A3A",
  `Pla. pyr` = "#B08B4F", `Sol. oct` = "#666666",
  MitoCarta = DATABASE_COLOURS[["MitoCarta"]], CORUM = "#5B6770", `GO Slim` = "#7A9A3C"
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
# pathway lists. type_pt() gives a level in points for theme elements, text_mm() in mm for
# geom_text().
type_size <- c(title = 10.5, subtitle = 7.2, label = 7, body = 6.4, dense = 5.6)
type_pt <- \(level) type_size[[level]]
text_mm <- \(level) type_pt(level) / .pt

# Subtitles and captions are markdown (ggtext), so lines break with <br>.
theme_figure <- function() {
  theme_bw(base_size = type_pt("body"), base_family = "Helvetica") +
    theme(
      panel.grid.minor = element_blank(),
      plot.title.position = "panel", plot.caption.position = "plot",
      plot.title = element_text(face = "bold", size = type_pt("title"), margin = margin(b = 0.5)),
      plot.subtitle = ggtext::element_markdown(
        face = "bold.italic", size = type_pt("subtitle"), colour = "grey40", lineheight = 1.15,
        margin = margin(b = 1)
      ),
      plot.caption = ggtext::element_markdown(
        hjust = 0, size = type_pt("dense"), colour = "grey30", lineheight = 1.15
      ),
      axis.title = element_text(face = "bold", size = type_pt("label")),
      axis.text = element_text(size = type_pt("body"), colour = "grey15"),
      strip.background = element_blank(),
      strip.text = element_text(face = "bold", size = type_pt("body")),
      legend.title = element_text(face = "bold", size = type_pt("label"), colour = "grey20"),
      legend.text = element_text(size = type_pt("body")),
      legend.key.size = unit(3, "mm"),
      legend.margin = margin(0, 0, 0, 0),
      legend.box.spacing = unit(1, "mm"),
      plot.margin = margin(1.5, 3, 1.5, 1.5)
    )
}
mm_of <- function(f) {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  f()
}
# Facet strips for blocks of columns (x) or rows (y), one colour per block in panel order: the
# colour on a light band. y_text sets the row strips' text (upright by default).
block_strips <- function(x = NULL, y = NULL, y_text = list(angle = 90)) {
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
    background_y = band(y),
    text_y = do.call(text, c(list(y), map(y_text, \(v) rep(v, length(y)))))
  )
}

# Panel letters written into the titles, hung left of the panel edge so the title text lines up
# with the subtitle; a patchwork, or a list of pages, takes the letter on its first plot.
# enrichVolcano's panels at the figures' type size and font.
EV_THEME <- enrichVolcano::plot_theme(base_size = type_size[["body"]], base_family = "Helvetica")
letter_titles <- function(plots) {
  hang <- function(prefix) {
    mm_of(\() {
      grob <- grid::textGrob(prefix, gp = grid::gpar(
        fontsize = type_pt("title"), fontface = "bold", fontfamily = "Helvetica"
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
        # patchwork clips a wrapped grob's title, so its letter cannot hang left.
        margin = margin(
          b = 0.5, l = if (inherits(p, "wrapped_patch")) 0 else -hang(prefix), unit = "mm"
        )
      ))
  }
  map2(plots, LETTERS[seq_along(plots)], add)
}

# p as the labels print it, without scientific notation.
format_p <- \(p) if_else(p < 0.001, "p < 0.001", sprintf("p = %.2g", p))
# Printed numbers take the minus sign in place of the hyphen sprintf() writes; r prints without its
# leading zero.
minus_sign <- \(x) str_replace_all(x, "-", "−")
drop_zero <- \(x, format = "%.2f") str_replace(sprintf(format, x), "^([+-]?)0\\.", "\\1.")

# Readable set names: the database prefix dropped, sentence case, acronyms restored by the ordered
# regex table in 00_Setup/Input/set_abbreviations.csv, unless 00_Setup/Input/set_short_names.csv
# names the set by hand; set_label() adds the database as a coloured square.
set_abbreviations <- readr::read_csv(input_path("set_abbreviations.csv"),
  show_col_types = FALSE, trim_ws = FALSE
)
set_short_names <- readr::read_csv(input_path("set_short_names.csv"), show_col_types = FALSE)
SET_PREFIX <- "^(HALLMARK|GOBP|GOCC|GOSLIM|REACTOME|KEGG|MITOCARTA|CORUM)_+"
short_name <- function(set) {
  s <- str_to_sentence(str_squish(str_replace_all(str_remove(set, SET_PREFIX), "_+", " ")))
  for (i in seq_len(nrow(set_abbreviations))) {
    s <- gsub(set_abbreviations$pattern[i], set_abbreviations$replacement[i], s,
      ignore.case = TRUE, perl = TRUE
    )
  }
  s <- str_replace(s, "^Negative regulation of", "Neg. reg. of") |>
    str_replace("^Positive regulation of", "Pos. reg. of")
  coalesce(set_short_names$short_name[match(str_remove(set, SET_PREFIX), set_short_names$set)], s)
}
# The database square, as markdown for ggtext; set_label() puts it after a set's name (none for GO
# Slim and CORUM).
square <- \(database) {
  paste0("<span style='color:", DATABASE_COLOURS[database], ";font-size:9pt'>■</span>")
}
set_label <- function(set, name = short_name(set)) {
  database <- c(
    GOBP = "GO:BP", REACTOME = "Reactome", HALLMARK = "Hallmark", KEGG = "KEGG",
    MITOCARTA = "MitoCarta"
  )[str_extract(set, "^[A-Z]+")]
  paste0(name, if_else(is.na(database), "", paste0(" ", square(database))))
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

SIG_LABEL <- sprintf("FDR ≤ %s", ALPHA)

# Columns of a dot grid: keys named by their labels, in column blocks block (one, or one per key).
grid_columns <- function(keys, block) {
  tibble(
    key = unname(keys), label = names(keys), column_block = factor(block, unique(block))
  ) |>
    mutate(column = factor(key, key))
}

# Dot grid, HRvLR's dot_grid(): cells (column, column_block, row, block, shade, value, p, sig)
# under columns (from grid_columns()). Dot area is -log10 p (P or FDR, named by size_name), capped
# at 4; a black ring marks sig cells. chosen (block, key and row) boxes each run of neighbouring
# rows in the column that chose them. y_text sets the row strips' text. Row labels are markdown.
dot_grid <- function(cells, columns, title, subtitle, fill_name, fill_limit, size_name,
                     chosen = NULL, y_text = list(angle = 90)) {
  cells <- mutate(cells, size = pmin(-log10(p), 4))
  col_blocks <- levels(droplevels(factor(cells$column_block)))
  row_blocks <- levels(droplevels(factor(cells$block)))
  columns <- mutate(columns, x = row_number(), .by = column_block)
  # A block's y runs from 1 at its bottom row.
  boxes <- if (NROW(chosen)) {
    chosen |>
      inner_join(
        mutate(distinct(cells, block, row), y = rank(as.integer(row)), .by = block),
        by = c("block", "row")
      ) |>
      inner_join(select(columns, key, column_block, x), by = "key") |>
      arrange(block, x, y) |>
      mutate(run = cumsum(c(1, diff(y) != 1)), .by = c(block, x)) |>
      summarise(
        xmin = x[1] - 0.44, xmax = x[1] + 0.44, ymin = min(y) - 0.5, ymax = max(y) + 0.5,
        .by = c(block, column_block, x, run)
      ) |>
      mutate(block = factor(block, row_blocks), column_block = factor(column_block, col_blocks))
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
      strip = block_strips(strong(col_blocks), strong(row_blocks), y_text)
    ) +
    scale_x_discrete(labels = set_names(as.character(columns$label), columns$key)) +
    scale_fill_change(fill_limit, fill_name) +
    scale_size(
      range = c(0.6, 3.6), limits = c(0, 4), breaks = -log10(c(0.1, 0.05, 0.01, 1e-4)),
      labels = c("0.1", "0.05", "0.01", "≤ 1e-4"), name = size_name
    ) +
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
      axis.text.y = ggtext::element_markdown(
        size = type_pt("dense"), colour = "grey10", face = "bold"
      ),
      axis.ticks = element_blank(), panel.spacing = unit(0.8, "mm")
    )
}

# A dot grid over the three comparison contrasts: cells hold contrast, row, block, shade, value, p
# and sig; the rest goes to dot_grid().
contrast_grid <- function(cells, ...) {
  columns <- grid_columns(set_names(COMPARISON_CONTRASTS, CONTRAST_SHORT), "Contrast")
  cells <- mutate(cells, column = factor(contrast, columns$key), column_block = factor("Contrast"))
  dot_grid(cells, columns, ...)
}

# Grid text in the figure type scale, for ComplexHeatmap's *_gp arguments.
le_gp <- \(level, ...) grid::gpar(fontsize = type_pt(level), fontfamily = "Helvetica", ...)
# The coloured group bar over a ComplexHeatmap's columns.
group_bar <- function(group, mm) {
  ComplexHeatmap::HeatmapAnnotation(
    group = group, col = list(group = GROUP_COLOURS), show_legend = FALSE,
    show_annotation_name = FALSE, simple_anno_size = unit(mm, "mm")
  )
}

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
display_name <- \(name) {
  str_replace_all(str_replace(name, "^Supplementary_(Figure|Table)_(\\d+)$", "S\\2_\\1"), "_", " ")
}
figure_legend <- function(name, values = list()) {
  at <- figure_paths(name)
  paragraphs_of <- \(file) str_split_1(paste(readLines(file), collapse = "\n"), "\n\n+")
  is_this <- \(p) str_starts(p, fixed(paste0(display_name(name), ".")))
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
    sprintf("**%s, page %d.** %s", display_name(name), page, pieces[part])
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
