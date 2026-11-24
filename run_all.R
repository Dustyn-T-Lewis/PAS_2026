# Runs the pipeline end to end, each script in its own R session so no step inherits objects or
# masked functions from the one before. Every script also runs alone; this file is a convenience.
# Processing runs first, then statistics, then the main and supplementary figures, each of which
# runs its 04_Figures panel scripts. Output from every script goes to run_all.log.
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
manuscript <- file.path(
  "05_Manuscript", "a_script",
  paste0(c(paste0("Figure_", 1:3), paste0("Supplementary_Figure_", 1:6)), ".R")
)

root <- here::here()
log_file <- file.path(root, "run_all.log")
invisible(file.create(log_file))
for (step in c(processing, statistics, manuscript)) {
  message(format(Sys.time(), "%H:%M:%S "), step)
  status <- system2("Rscript", c(shQuote(file.path(root, step)), ">>", shQuote(log_file), "2>&1"))
  if (status != 0) stop("failed: ", step, " (see run_all.log)")
}
message("done")
