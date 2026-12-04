# Complexes, exploratory and not part of the manuscript: protein complexes and MitoCarta pathways by
# singscore, on one A4 page with its legend (04_Exploratory/exploratory_legends.txt), and
# Complexes_Table.xlsx with every complex and MitoCarta pathway test behind it.
source(here::here("00_Setup", "Shared_functions", "figures.R"))
source(here::here("00_Setup", "Shared_functions", "tables.R"))

panels <- run_panels("Complexes")
fit <- readRDS(output_path("02_Statistics", "01_Fit", "fit.rds"))
legend <- figure_legend("Complexes", values = list(
  alpha = ALPHA, per_group = max(table(fit$targets$group))
))
save_supplement(panels$A_complexes$plot, page_legends(legend), "Complexes",
  figure_mm = panels$A_complexes$height_mm
)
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
