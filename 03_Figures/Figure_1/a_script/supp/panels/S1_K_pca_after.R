# Supplementary Figure 1 K: the proteome after removing sv1 (limma::removeBatchEffect, the four
# group means kept), drawn as panel J, each component turned to agree with its namesake before
# (04_PCA). Its PERMANOVA is the one with sv1 fitted first on the unadjusted values, since the
# adjusted values are for display only.
source(here::here("00_Setup", "Shared_functions", "helpers.R"))

inputs <- c(pca = output_path("02_Statistics", "04_PCA", "pca.rds"))
pca <- readRDS(inputs[["pca"]])
MITO_LABEL <- "MitoCarta share\n(envfit)"
proteins <- format(pca$proteins, big.mark = ",")

plot <- pca_panel(
  pca$after_scores, pca$after_variance, "After removing sv1, group means kept",
  str_glue(
    "{proteins} proteins; {nrow(pca$after_scores)} mice; PERMANOVA, sv1 fitted first"
  ),
  pca$sv1_permanova, with(pca$after_mito_vector, tibble(x = PC1, y = PC2, label = MITO_LABEL))
)

list(
  plot = plot,
  data = bind_rows(
    mutate(select(pca$after_scores, sample_id, group, PC1, PC2), what = "score"),
    mutate(pca$after_mito_vector, sample_id = MITO_LABEL, what = "envfit arrow")
  )
)
