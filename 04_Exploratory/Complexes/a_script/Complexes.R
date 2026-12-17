# Complexes, exploratory and not part of the manuscript: protein complexes and MitoCarta pathways by
# singscore, on one A4 page with its legend (04_Exploratory/exploratory_legends.txt), and
# Complexes_Table.xlsx with every complex and MitoCarta pathway test behind it.
source(here::here("00_Setup", "Shared_functions", "figures.R"))
source(here::here("00_Setup", "Shared_functions", "tables.R"))

panels <- run_panels("Complexes")
fit <- readRDS(output_path("02_Statistics", "01_Fit", "fit.rds"))
targets <- readRDS(
  output_path("01_Processing", "02_Quantification", "proteins.rds")
)$proteins$targets
legend <- legend_of("Complexes", values = list(
  alpha = ALPHA, per_group = max(table(targets$group))
))
save_figure(panels$A_complexes$plot, "Complexes", 178, page_height(legend), legend)
in_scope <- \(x) filter(x, level == "complex" | collection == "MitoCarta") |> rename(set = feature)
write_figure_table(list(Complexes = panels),
  full = list(
    score_contrasts = in_scope(fit$score_contrasts),
    score_associations = in_scope(fit$score_associations)
  ),
  holds = c(
    score_contrasts = "Every CORUM complex and MitoCarta pathway score in every contrast (01_Fit).",
    score_associations = paste(
      "Every CORUM complex and MitoCarta pathway score at every trait within each sex (01_Fit)."
    )
  )
)
