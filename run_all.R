# Runs the pipeline end to end, each script in its own R session so no step inherits objects or
# masked functions from the one before. Every script also runs alone; this file is a convenience.
# Processing runs first, then statistics, then the three main figures, each of which also runs the
# supplementary figures filed under it, then the exploratory figures. The figure scripts copy the
# paper's figures and tables to Manuscript/. Output from every script goes to run_all.log.
#
#   Rscript run_all.R

processing <- file.path("01_Processing", c(
  "01_Filtering/a_script/01_filtering.R",
  "02_Quantification/a_script/02_quantification.R",
  "03_Design/a_script/03_design.R",
  "04_Gene_Sets/a_script/04_gene_sets.R",
  "05_Scores/a_script/05_scores.R",
  "06_Modules/a_script/06_modules.R"
))
statistics <- file.path("02_Statistics", c(
  "01_Fit/a_script/01_fit.R",
  "02_Composition/a_script/02_composition.R",
  "03_Enrichment/a_script/03_enrichment.R",
  "04_PCA/a_script/04_pca.R",
  "05_Sensitivity/a_script/05_sensitivity.R"
))
figures <- c(
  file.path("03_Figures", paste0("Figure_", 1:3), "a_script", paste0("Figure_", 1:3, ".R")),
  file.path("04_Exploratory", c("Complexes", "Modules"), "a_script", c("Complexes.R", "Modules.R"))
)

root <- here::here()
log_file <- file.path(root, "run_all.log")
invisible(file.create(log_file))
for (step in c(processing, statistics, figures)) {
  message(format(Sys.time(), "%H:%M:%S "), step)
  status <- system2("Rscript", c(shQuote(file.path(root, step)), ">>", shQuote(log_file), "2>&1"))
  if (status != 0) stop("failed: ", step, " (see run_all.log)")
}
# The version of every package the scripts call, recorded once for the whole run.
used <- unique(renv::dependencies(root, progress = FALSE)$Package)
versions <- sessioninfo::package_info(used, dependencies = FALSE)
write.csv(
  with(versions, data.frame(package, version = ondiskversion, source)),
  file.path(root, "00_Setup", "package_versions.csv"),
  row.names = FALSE
)
message("done")
