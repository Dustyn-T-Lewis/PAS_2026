# What shapes the whole proteome: PCA of the twenty mice on the normalised full universe (centred,
# not scaled), PERMANOVA (vegan::adonis2, Euclidean, sequential terms) for sex, treatment and their
# interaction, a dispersion check (betadisper by group), and the MitoCarta share fitted onto
# PC1-PC2 (vegan::envfit). The PERMANOVA is run again with sv1 as the first sequential term on the
# same unadjusted distances, so the design terms are read after sv1 without spending a df on
# removing it first (limma's removeBatchEffect help: its output is "not intended to be used to
# prepare data for linear modeling").

source(here::here("00_Setup", "Shared_functions", "helpers.R"))

N_COMPONENTS <- 4
PERMUTATIONS <- 999
out <- stage_paths("02_Statistics", "04_PCA")
quant <- readRDS(output_path("01_Processing", "02_Quantification", "proteins.rds"))
study_design <- readRDS(output_path("01_Processing", "03_Design", "design.rds"))
samples <- as_tibble(quant$proteins$targets) |>
  select(sample_id, treatment, sex, group) |>
  mutate(
    pct_mito = quant$pct_mito, run_depth = study_design$surrogate$run_depth_log2,
    sv1 = study_design$design[, "sv1"]
  )
open_report(out)

permanova_of <- function(distances, terms = "sex * treatment") {
  set.seed(SEED)
  vegan::adonis2(as.formula(paste("distances ~", terms)),
    data = samples, permutations = PERMUTATIONS, by = "terms"
  ) |>
    as_tibble(rownames = "term") |>
    select(term, df = Df, r2 = R2, f = `F`, p = `Pr(>F)`)
}
E <- quant$E_norm$full
pca <- prcomp(t(E), center = TRUE, scale. = FALSE)
variance <- pca$sdev^2 / sum(pca$sdev^2)
permanova <- permanova_of(dist(t(E)))
dispersion <- vegan::betadisper(dist(t(E)), samples$group)
set.seed(SEED)
dispersion_p <- vegan::permutest(dispersion, permutations = PERMUTATIONS)$tab[1, "Pr(>F)"]
sv1_permanova <- permanova_of(dist(t(E)), "sv1 + sex * treatment")
plot(dispersion, main = "Proteome dispersion")

set.seed(SEED)
mito_fit <- vegan::envfit(pca$x[, 1:2], samples["pct_mito"], permutations = PERMUTATIONS)
mito_vector <- tibble(
  PC1 = mito_fit$vectors$arrows[1, 1], PC2 = mito_fit$vectors$arrows[1, 2],
  r2 = unname(mito_fit$vectors$r), p = unname(mito_fit$vectors$pvals)
)
group <- factor(samples$group, FIGURE_GROUPS)
pc_scores <- pca$x[, 1:2]
vegan::ordiplot(pc_scores, type = "n", main = "Proteome PCA")
points(pc_scores, pch = SEX_SHAPES[samples$sex], col = GROUP_COLOURS[as.character(group)])
vegan::ordiellipse(pc_scores, group, kind = "sd", col = GROUP_COLOURS[levels(group)])
plot(mito_fit, col = "grey20")
legend("topleft", levels(group), col = GROUP_COLOURS[levels(group)], pch = 16, bty = "n")
invisible(dev.off())

proteome_scores <- bind_cols(as_tibble(pca$x[, seq_len(N_COMPONENTS)]), samples)

saveRDS(
  list(
    proteome_scores = proteome_scores, proteome_variance = variance,
    permanova = permanova, mito_vector = mito_vector,
    sv1_permanova = sv1_permanova, permutations = PERMUTATIONS, proteins = nrow(E)
  ),
  file.path(out$data, "pca.rds")
)
write_workbook(
  list(
    proteome_scores = mutate(proteome_scores, sex = SEX_NAMES[sex]),
    proteome_variance = tibble(component = seq_along(variance), share = variance),
    permanova = mutate(permanova, dispersion_p = c(dispersion_p, rep(NA, nrow(permanova) - 1))),
    mito_vector = mito_vector,
    sv1_permanova = sv1_permanova
  ),
  c(
    "Proteome PCA scores of the twenty mice, normalised full universe, centred without scaling.",
    "Share of proteome variance per component.",
    str_glue(
      "Proteome PERMANOVA (adonis2, Euclidean, {PERMUTATIONS} permutations, sequential); ",
      "betadisper p, row 1."
    ),
    "MitoCarta share fitted onto PC1-PC2 (envfit): unit direction, R² and permutation p.",
    str_glue(
      "Proteome PERMANOVA with sv1 as the first sequential term (adonis2, Euclidean, ",
      "unadjusted values, {PERMUTATIONS} permutations, same seed)."
    )
  ),
  out$workbook
)
