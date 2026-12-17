# Packages the pipeline needs that its scripts never name, listed so renv.lock records them:
# limpa::readDIANN reads the parquet report through nanoparquet, and enrichVolcano::plot_scatter
# prints the interval for Spearman's rho through correlation.
library(nanoparquet)
library(correlation)
