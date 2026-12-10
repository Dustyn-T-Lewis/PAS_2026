# The models panels M and N compare (05_Sensitivity), in the order panel M draws them, with
# their labels and colours. Every model includes the four group means. Sources figures.R.
source(here::here("00_Setup", "Shared_functions", "figures.R"))

sens <- readRDS(output_path("02_Statistics", "05_Sensitivity", "sensitivity.rds"))
MODEL_LABELS <- c(
  `no adjustment` = "None", baseline = "sv1 (baseline)", `run depth instead of sv1` = "Run depth",
  `pellet share covariate` = "sv1 + mito", `model C` = "sv1 + mito + contractile",
  `model B` = "Depth + mito + contractile"
)
MODEL_COLOURS <- set_names(
  c("grey62", "grey20", "#1B9E77", "#7570B3", "#A6761D", "#E6AB02"), MODEL_LABELS
)
model_label <- \(variant) factor(MODEL_LABELS[variant], MODEL_LABELS)
