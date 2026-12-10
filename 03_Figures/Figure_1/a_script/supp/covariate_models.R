# What panels M to Q share: the models that change the covariates (05_Sensitivity), their names
# and colours, in the order the page draws them. Sources figures.R.
source(here::here("00_Setup", "Shared_functions", "figures.R"))

sens <- readRDS(output_path("02_Statistics", "05_Sensitivity", "sensitivity.rds"))
COVARIATE_NAMES <- c(
  baseline = "Baseline: groups + sv1", `no adjustment` = "No adjustment: groups",
  `run depth instead of sv1` = "Run depth instead of sv1",
  `pellet share covariate` = "Baseline + MitoCarta share",
  `model B` = "Model B: groups + depth + shares", `model C` = "Model C: baseline + shares"
)
COVARIATE_COLOURS <- set_names(
  c("grey20", "grey62", "#1B9E77", "#7570B3", "#E6AB02", "#A6761D"), COVARIATE_NAMES
)
covariate_name <- \(variant) factor(COVARIATE_NAMES[variant], COVARIATE_NAMES)
