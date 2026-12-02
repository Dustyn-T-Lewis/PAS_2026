# Supplementary Figure 1 B: the phenotypes, scaled, in principal components, each trait's loading as
# an arrow named at its head, and the PERMANOVA for sex and treatment (04_PCA).
source(here::here("00_Setup", "Shared_functions", "helpers.R"))

inputs <- c(pca = output_path("02_Statistics", "04_PCA", "pca.rds"))
pca <- readRDS(inputs[["pca"]])
scores <- pca$phenotype_scores
loadings <- pca$phenotype_loadings |>
  transmute(
    x = PC1 / max(abs(c(PC1, PC2))), y = PC2 / max(abs(c(PC1, PC2))),
    label = TRAIT_SHORT[phenotype]
  )

plot <- pca_panel(
  scores, pca$phenotype_variance, "Phenotype PCA",
  str_glue("{nrow(loadings)} traits, scaled; {nrow(scores)} mice; PERMANOVA top right"),
  pca$phenotype_permanova, loadings
)

list(
  plot = plot,
  data = bind_rows(
    mutate(select(scores, sample_id, group, PC1, PC2), what = "score"),
    mutate(pca$phenotype_loadings, what = "loading", sample_id = phenotype)
  )
)
