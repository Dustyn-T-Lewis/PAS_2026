# What shapes the whole proteome and the phenotypes. Proteome: PCA of the twenty mice on the
# normalised full universe (centred, not scaled), PERMANOVA (vegan::adonis2, Euclidean, sequential
# terms) for sex, treatment and their interaction, a dispersion check (betadisper by group), the R²
# of each design factor, the pellet's MitoCarta share and run depth on PC1 to PC4, and the
# MitoCarta share fitted onto PC1-PC2 (vegan::envfit). The PERMANOVA is run again with sv1 as the
# first sequential term on the same unadjusted distances, so the design terms are read after sv1
# without spending a df on removing it first (limma's removeBatchEffect help: its output is "not
# intended to be used to prepare data for linear modeling"). For display only, the proteome is
# ordinated again after removing sv1 (limma::removeBatchEffect, the four group means protected),
# and each covariate's hold on the proteins is read before and after as the median |Spearman rho|
# across proteins. Phenotypes: PCA of the six traits, scaled, with the same PERMANOVA.

source(here::here("00_Setup", "Shared_functions", "helpers.R"))

N_COMPONENTS <- 4
PERMUTATIONS <- 999
# The chance level of the median |rho|: the same median against a permuted covariate.
CHANCE_PERMUTATIONS <- 200
COVARIATES <- c(
  sv1 = "sv1", run_depth = "Run depth (log2)", mito_share = "MitoCarta share",
  hb = "Haemoglobin share", go_muscle_fiber = "Contractile muscle fibre",
  go_sr_membrane = "SR membrane"
)

out <- stage_paths("02_Statistics", "04_PCA")
inputs <- c(
  fit = output_path("02_Statistics", "01_Fit", "fit.rds"),
  filtering = output_path("01_Processing", "01_Filtering", "precursors_filtered.rds"),
  design = output_path("01_Processing", "03_Design", "design.rds"),
  composition = output_path("02_Statistics", "02_Composition", "composition.rds")
)
fit <- readRDS(inputs[["fit"]])
run_qc <- readRDS(inputs[["filtering"]])$run_qc
d <- readRDS(inputs[["design"]])
pellet <- readRDS(inputs[["composition"]])$pellet
samples <- as_tibble(fit$targets) |>
  select(sample_id, treatment, sex, group) |>
  mutate(pct_mito = fit$pct_mito[sample_id], run_depth = run_depth_log2(run_qc, sample_id)) |>
  left_join(
    select(run_qc, sample_id, precursors, protein_groups = proteins, raw_signal_rel = raw_rel),
    by = "sample_id"
  )

permanova_of <- function(distances, terms = "sex * treatment") {
  set.seed(SEED)
  vegan::adonis2(as.formula(paste("distances ~", terms)),
    data = samples, permutations = PERMUTATIONS, by = "terms"
  ) |>
    as.data.frame() |>
    rownames_to_column("term") |>
    as_tibble() |>
    select(term, df = Df, r2 = R2, f = `F`, p = `Pr(>F)`)
}
# test = FALSE gives the components alone, for an ordination drawn but not tested.
ordinate <- function(x, scale, test = TRUE) {
  pca <- prcomp(x, center = TRUE, scale. = scale)
  variance <- pca$sdev^2 / sum(pca$sdev^2)
  if (!test) {
    return(list(pca = pca, variance = variance))
  }
  distances <- dist(if (scale) scale(x) else x)
  permanova <- permanova_of(distances)
  dispersion <- vegan::betadisper(distances, samples$group)
  set.seed(SEED)
  dispersion_test <- vegan::permutest(dispersion, permutations = PERMUTATIONS)
  list(
    pca = pca, variance = variance, permanova = permanova,
    dispersion = dispersion, dispersion_p = dispersion_test$tab[1, "Pr(>F)"]
  )
}
E <- fit$E_norm$full[, samples$sample_id]
stopifnot(
  identical(rownames(d$design), samples$sample_id), identical(pellet$sample_id, samples$sample_id)
)
adjusted <- limma::removeBatchEffect(E,
  covariates = d$design[, "sv1"], design = model.matrix(~ 0 + group, samples)
)
samples$sv1 <- d$design[, "sv1"]
proteome <- ordinate(t(E), scale = FALSE)
sv1_permanova <- permanova_of(dist(t(E)), "sv1 + sex * treatment")
after_sv1 <- ordinate(t(adjusted), scale = FALSE, test = FALSE)
# A component's sign is arbitrary; each after-sv1 component is turned to agree with its namesake
# before, so the two ordinations read the same way round.
flip <- sign(diag(cor(proteome$pca$x[, 1:N_COMPONENTS], after_sv1$pca$x[, 1:N_COMPONENTS])))
after_sv1$pca$x[, 1:N_COMPONENTS] <- sweep(after_sv1$pca$x[, 1:N_COMPONENTS], 2, flip, `*`)
phenotype <- ordinate(as.matrix(fit$phenotypes[PHENOTYPES]), scale = TRUE)

mito_envfit <- function(o) {
  set.seed(SEED)
  vegan::envfit(o$pca$x[, 1:2], samples["pct_mito"], permutations = PERMUTATIONS)
}
mito_vector_of <- function(f) {
  tibble(
    PC1 = f$vectors$arrows[1, 1], PC2 = f$vectors$arrows[1, 2],
    r2 = unname(f$vectors$r), p = unname(f$vectors$pvals)
  )
}
mito_fit <- mito_envfit(proteome)
mito_vector <- mito_vector_of(mito_fit)
mito_vector_after <- mito_vector_of(mito_envfit(after_sv1))

covariates <- pellet |>
  mutate(sv1 = d$design[, "sv1"], run_depth = samples$run_depth) |>
  select(all_of(names(COVARIATES)))
median_rho <- \(x, v) median(abs(cor(t(x), v, method = "spearman")))
covariate_rho <- map(list(before = E, after = adjusted), \(x) {
  map_dbl(covariates, \(v) median_rho(x, v))
}) |>
  as_tibble() |>
  mutate(covariate = names(COVARIATES), label = COVARIATES, .before = 1)
set.seed(SEED)
rho_chance <- median(replicate(CHANCE_PERMUTATIONS, median_rho(E, sample(nrow(samples)))))

codes <- transmute(samples,
  Sex = if_else(sex == "M", 1, -1),
  Treatment = if_else(treatment == "PAS", 1, -1),
  `Treatment × sex` = Treatment * Sex,
  `MitoCarta share` = pct_mito,
  `Run depth (log2 precursors)` = run_depth
)
component_r2 <- expand_grid(component = seq_len(N_COMPONENTS), factor = names(codes)) |>
  mutate(
    r2 = map2_dbl(component, factor, \(k, f) cor(proteome$pca$x[, k], codes[[f]])^2),
    pc = sprintf("PC%d (%.1f%%)", component, 100 * proteome$variance[component])
  )
scores <- function(o, n) {
  as_tibble(o$pca$x[, seq_len(n)]) |>
    bind_cols(samples, .name_repair = "minimal")
}
proteome_scores <- scores(proteome, N_COMPONENTS)
after_scores <- scores(after_sv1, N_COMPONENTS)
phenotype_scores <- select(scores(phenotype, 2), -c(run_depth, protein_groups, raw_signal_rel))
phenotype_loadings <- as_tibble(phenotype$pca$rotation[, 1:2], rownames = "phenotype")

group <- factor(samples$group, FIGURE_GROUPS)
plot_index <- preview_pdf(file.path(out$reports, "04_pca.pdf"), list(
  "proteome PCA" = \() {
    xy <- proteome$pca$x[, 1:2]
    vegan::ordiplot(xy, type = "n", main = "Proteome PCA")
    points(xy, pch = SEX_SHAPES[samples$sex], col = GROUP_COLOURS[as.character(group)])
    vegan::ordiellipse(xy, group, kind = "sd", col = GROUP_COLOURS[levels(group)])
    plot(mito_fit, col = "grey20")
    legend("topleft", levels(group), col = GROUP_COLOURS[levels(group)], pch = 16, bty = "n")
  },
  "phenotype PCA" = \() biplot(phenotype$pca, xlabs = samples$group, cex = 0.6),
  "proteome dispersion by group" = \() plot(proteome$dispersion, main = "Proteome dispersion")
))

saveRDS(
  list(
    proteome_scores = proteome_scores, proteome_variance = proteome$variance,
    permanova = proteome$permanova, component_r2 = component_r2, mito_vector = mito_vector,
    after_scores = after_scores, after_variance = after_sv1$variance,
    sv1_permanova = sv1_permanova, permutations = PERMUTATIONS, proteins = nrow(E),
    after_mito_vector = mito_vector_after,
    covariate_rho = covariate_rho, rho_chance = rho_chance,
    chance_permutations = CHANCE_PERMUTATIONS,
    phenotype_scores = phenotype_scores, phenotype_variance = phenotype$variance,
    phenotype_permanova = phenotype$permanova, phenotype_loadings = phenotype_loadings
  ),
  file.path(out$data, "pca.rds")
)
write_workbook(
  list(
    proteome_scores = mutate(proteome_scores, sex = SEX_NAMES[sex]),
    proteome_variance = tibble(component = seq_along(proteome$variance), share = proteome$variance),
    permanova = mutate(proteome$permanova, dispersion_p = c(
      proteome$dispersion_p, rep(NA, nrow(proteome$permanova) - 1)
    )),
    component_r2 = select(component_r2, component, factor, r2),
    mito_vector = mito_vector,
    after_scores = mutate(after_scores, sex = SEX_NAMES[sex]),
    after_variance = tibble(component = seq_along(after_sv1$variance), share = after_sv1$variance),
    sv1_permanova = sv1_permanova,
    after_mito_vector = mito_vector_after,
    covariate_rho = mutate(covariate_rho, chance = rho_chance),
    phenotype_scores = mutate(phenotype_scores, sex = SEX_NAMES[sex]),
    phenotype_loadings = phenotype_loadings,
    phenotype_permanova = mutate(phenotype$permanova, dispersion_p = c(
      phenotype$dispersion_p, rep(NA, nrow(phenotype$permanova) - 1)
    )),
    plot_index = plot_index
  ),
  c(
    "Proteome PCA scores of the twenty mice, normalised full universe, centred, not scaled.",
    "Share of proteome variance per component.",
    str_glue(
      "Proteome PERMANOVA (adonis2, Euclidean, {PERMUTATIONS} permutations, sequential); ",
      "betadisper p, row 1."
    ),
    "R² of each design factor, the MitoCarta share and run depth on PC1 to PC4.",
    "MitoCarta share fitted onto PC1-PC2 (envfit): unit direction, R² and permutation p.",
    paste(
      "Proteome PCA scores after removing sv1 (removeBatchEffect, group means kept), each",
      "component's sign matched to the one before."
    ),
    "Share of proteome variance per component after removing sv1.",
    str_glue(
      "Proteome PERMANOVA with sv1 as the first sequential term (adonis2, Euclidean, ",
      "unadjusted values, {PERMUTATIONS} permutations, same seed)."
    ),
    "MitoCarta share fitted onto PC1-PC2 after removing sv1 (envfit).",
    str_glue(
      "Median |Spearman rho| across proteins with each covariate before and after removing sv1; ",
      "chance: the same median against a permuted covariate ({CHANCE_PERMUTATIONS} permutations)."
    ),
    "Phenotype PCA scores, six traits scaled.",
    "Phenotype PCA loadings on PC1 and PC2.",
    "Phenotype PERMANOVA on scaled traits; betadisper p on row 1.",
    "Which PDF page shows what."
  ),
  out$workbook
)

proteome$permanova
sv1_permanova
covariate_rho
phenotype$permanova
