# The table behind each figure: c_data/Supplementary_Table_<n>.xlsx for a main figure and its
# supplement, written by the main figure's script, and <name>_Table.xlsx for an exploratory
# folder: index, then one sheet per drawn panel, main then supplement (A_pathways, S_A_filtering;
# a panel whose data is a list of tables gives one sheet per table), then the full results. A
# panel with no data gives no sheet. Sourced, after figures.R, by the composites that write a
# table.

# What each column holds (00_Setup/Input/column_meanings.csv), so the index can say it once for
# every sheet. Columns take the house names (house_names()); a list column is written as its
# members joined by ";". A column with no meaning stops the build.
# Each mouse's column in the per-mouse sheets takes its meaning from metadata.csv.
mouse_columns <- readr::read_csv(input_path("metadata.csv"), show_col_types = FALSE)
COLUMN_MEANINGS <- c(
  tibble::deframe(readr::read_csv(input_path("column_meanings.csv"), show_col_types = FALSE)),
  with(mouse_columns, set_names(
    sprintf("log2 abundance in this mouse (%s, %s; run %s)", treatment, sex, run), sample_id
  ))
)

# panels: run_panels() output per figure, named by figure, main first; full: named tables with
# holds saying what each is. A panel whose data is a list of tables gives one sheet per table, each
# with the panel's description and its own name.
write_figure_table <- function(panels, full = list(), holds = character()) {
  sheets <- imap(panels, \(figure, name) {
    prefix <- figure_paths(name)$sheet_prefix
    imap(compact(map(figure, "data")), \(d, p) {
      if (is.data.frame(d)) {
        return(list(list(sheet = paste0(prefix, p), data = d, holds = figure[[p]]$holds)))
      }
      imap(d, \(x, k) {
        list(
          sheet = paste0(prefix, str_sub(p, 1, 1), "_", k), data = x,
          holds = paste0(figure[[p]]$holds, " This sheet: ", k, ".")
        )
      })
    })
  }) |>
    list_flatten() |>
    list_flatten() |>
    c(imap(full, \(x, k) list(sheet = k, data = x, holds = holds[[k]])))
  names(sheets) <- map_chr(sheets, "sheet")
  stopifnot(!anyDuplicated(names(sheets)), nchar(names(sheets)) <= 31)
  tables <- map(sheets, \(x) {
    mutate(house_names(as_tibble(x$data)), across(where(is.list), collapse_members))
  })
  unknown <- setdiff(unlist(map(tables, names)), names(COLUMN_MEANINGS))
  if (length(unknown) > 0) stop("no meaning in COLUMN_MEANINGS for: ", toString(unknown))
  index <- tibble(
    sheet = names(tables), rows = map_int(tables, nrow), columns = map_int(tables, ncol),
    holds = map_chr(sheets, "holds"),
    column_meanings = map_chr(tables, \(x) {
      paste0(names(x), ": ", COLUMN_MEANINGS[names(x)], collapse = "; ")
    })
  )
  at <- figure_paths(names(panels)[1])
  dir.create(dirname(at$table), showWarnings = FALSE)
  writexl::write_xlsx(c(list(index = index), tables), at$table)
  if (at$kind != "exploratory") to_manuscript(at$table, "Supplementary_Tables")
}
