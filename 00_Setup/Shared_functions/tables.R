# The table behind each figure: c_data/Supplementary_Table_<n>.xlsx for a main figure and its
# supplement, written by the main figure's script, and <name>_Table.xlsx for an exploratory
# folder. One sheet per drawn panel, main then supplement (A_pathways, S_A_filtering), then the
# full results. Columns take the house names (house_names()); a list column is written as its
# members joined by ";". Sourced, after figures.R, by the composite scripts that write a table.

# panels: run_panels() output per figure, named by figure, main first; full: named tables. A panel
# whose data is a list of tables gives one sheet per table (A_rows, A_cells); a panel with no data
# gives no sheet.
write_figure_table <- function(panels, full = list()) {
  sheets <- imap(panels, \(figure, name) {
    prefix <- figure_paths(name)$sheet_prefix
    imap(compact(map(figure, "data")), \(panel_data, panel) {
      if (is.data.frame(panel_data)) {
        return(set_names(list(panel_data), paste0(prefix, panel)))
      }
      set_names(panel_data, paste0(prefix, str_sub(panel, 1, 1), "_", names(panel_data)))
    }) |>
      unname() |>
      list_flatten()
  }) |>
    unname() |>
    list_flatten() |>
    c(full) |>
    map(\(sheet) mutate(house_names(as_tibble(sheet)), across(where(is.list), collapse_members)))
  paths <- figure_paths(names(panels)[1])
  dir.create(dirname(paths$table), showWarnings = FALSE)
  writexl::write_xlsx(sheets, paths$table)
  if (paths$kind != "exploratory") to_manuscript(paths$table, "Supplementary_Tables")
}
