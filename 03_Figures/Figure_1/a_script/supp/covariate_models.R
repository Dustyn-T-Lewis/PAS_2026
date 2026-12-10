# What panels M and N share: the models that change the covariates (05_Sensitivity), their names
# and colours, in the order the page draws them. Sources figures.R.
source(here::here("00_Setup", "Shared_functions", "figures.R"))

sens <- readRDS(output_path("02_Statistics", "05_Sensitivity", "sensitivity.rds"))
COVARIATE_NAMES <- c(
  `no adjustment` = "No adjustment: groups", baseline = "Baseline: groups + sv1",
  `run depth instead of sv1` = "Run depth instead of sv1",
  `pellet share covariate` = "Baseline + MitoCarta share",
  `model C` = "Model C: baseline + shares", `model B` = "Model B: groups + depth + shares"
)
COVARIATE_COLOURS <- set_names(
  c("grey62", "grey20", "#1B9E77", "#7570B3", "#A6761D", "#E6AB02"), COVARIATE_NAMES
)
covariate_name <- \(variant) factor(COVARIATE_NAMES[variant], COVARIATE_NAMES)
