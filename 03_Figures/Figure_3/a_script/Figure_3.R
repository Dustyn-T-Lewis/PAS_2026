# Figure 3, the proteins behind the main pathway calls: panel A with its title and a one-line note
# under it (the full caption is in 03_Figures/README.md); Supplementary Table 3 with every
# leading-edge protein of every Figure 1 and Figure 2 row, with its fibre r.
source(here::here("00_Setup", "Shared_functions", "helpers.R"))

panels <- run_panels("Figure_3")
notes <- sprintf(
  paste(
    "Figure 1 rows with |fibre r| < %s and FDR ≤ %s under models B and C. Cells: log2 abundance",
    "minus the protein's mean in its own sex's VEH mice; left strip: the protein's |fibre r|."
  ),
  FIBRE_R, ALPHA
)
figure <- panels$A_leading_edge$plot +
  figure_annotation("Proteins behind the main pathway calls", notes = notes)
save_figure(figure, "Figure_3", height_mm = panels$A_leading_edge$height_mm + 6 + notes_mm(notes))
enr <- readRDS(output_path("02_Statistics", "03_Enrichment", "enrichment.rds"))
sens <- readRDS(output_path("02_Statistics", "05_Sensitivity", "sensitivity.rds"))
figure_1 <- contrast_rows(enr, sens)
rows <- list(`Figure 1` = figure_1, `Figure 2` = trait_rows(enr, 2, skip = figure_1$term))
quant <- readRDS(output_path("01_Processing", "02_Quantification", "proteins.rds"))
data <- heatmap_data(
  readRDS(output_path("02_Statistics", "01_Fit", "fit.rds")),
  readRDS(output_path("02_Statistics", "02_Composition", "composition.rds"))$pellet,
  quant$proteins$other$n.observations, enr$protein_fibre_r
)
leading_edges <- imap(rows, \(s, figure) {
  leading_edge_proteins(s, data$stats, n = Inf) |>
    transmute(figure, set = term, key, universe, feature, gene, effect, fibre_r)
}) |>
  list_rbind()
write_figure_table(panels, "Figure_3",
  full = list(leading_edges = leading_edges),
  holds = c(leading_edges = paste(
    "Every leading-edge protein of every Figure 1 and Figure 2 row, at the contrast or trait that",
    "chose the row, with its fibre r."
  ))
)
