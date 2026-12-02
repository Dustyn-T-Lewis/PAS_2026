# Supplementary Figure 1 J: the normalised proteome of every mouse in principal components, the
# PERMANOVA for sex and treatment, and the direction in which the pellet's MitoCarta share rises
# (envfit), from 04_PCA.
source(here::here("00_Setup", "Shared_functions", "helpers.R"))

inputs <- c(pca = output_path("02_Statistics", "04_PCA", "pca.rds"))
pca <- readRDS(inputs[["pca"]])
MITO_LABEL <- "MitoCarta share\n(envfit)"
proteins <- format(pca$proteins, big.mark = ",")

plot <- pca_panel(
  pca$proteome_scores, pca$proteome_variance, "Normalised proteome",
  str_glue(
    "{proteins} proteins; {nrow(pca$proteome_scores)} mice; PERMANOVA top right"
  ),
  pca$permanova, with(pca$mito_vector, tibble(x = PC1, y = PC2, label = MITO_LABEL))
)

list(
  plot = plot,
  data = bind_rows(
    mutate(select(pca$proteome_scores, sample_id, group, PC1, PC2), what = "score"),
    mutate(pca$mito_vector, sample_id = MITO_LABEL, what = "envfit arrow")
  )
)
