# Every model the later steps read, fitted once on all mice on 01_Processing/03_Design's design:
# proteins by limpa's dpcDE per universe, scores by limma and module eigengenes by least squares,
# each with the three comparison contrasts and a per-sex association with each phenotype. The
# association asks whether a feature tracks the phenotype among mice given the same treatment.

source(here::here("00_Setup", "Shared_functions", "helpers.R"))
library(limpa)

out <- stage_paths("02_Statistics", "01_Fit")
quant <- readRDS(output_path("01_Processing", "02_Quantification", "proteins.rds"))
study_design <- readRDS(output_path("01_Processing", "03_Design", "design.rds"))
scores <- readRDS(output_path("01_Processing", "05_Scores", "scores.rds"))
targets <- quant$proteins$targets
phenotypes <- readxl::read_excel(input_path("phenotypes.xlsx"), "phenotypes") |>
  select(mouse, sample_label, treatment, sex, group, all_of(PHENOTYPES))
phenotypes <- phenotypes[match(targets$mouse, phenotypes$mouse), ]
female <- as.numeric(targets$sex == "F")
contrasts <- study_design$contrasts[, COMPARISON_CONTRASTS]
# propTrueNull reads the share of true nulls off the p-value distribution, which a few dozen tests
# cannot shape.
PI0_MIN_TESTS <- 100
# Mice per group with an observed precursor for the protein; the rest of its values are limpa's
# inference. Every protein table carries these counts.
observed <- quant$proteins$other$n.observations[, targets$sample_id] > 0
detected <- map(set_names(FIGURE_GROUPS, paste0("detected_", FIGURE_GROUPS)), \(g) {
  unname(rowSums(observed[, targets$group == g, drop = FALSE]))
})
genes <- as_tibble(quant$proteins$genes, rownames = "feature") |>
  transmute(feature, gene = first_symbol(Genes), genes = Genes, is_mito) |>
  bind_cols(as_tibble(detected))
open_report(out)

# The phenotype design: the main design (a mean per group and one sv1 slope) with the z-scored
# phenotype's slope within each sex, each slope read as its own coefficient.
SLOPES <- c(female = "slope_F", male = "slope_M")
association_design <- function(x) {
  z <- as.numeric(scale(x))
  cbind(study_design$design, slope_F = z * female, slope_M = z * (1 - female))
}

tidy <- function(fit, coefs) {
  map(coefs, \(k) {
    limma::topTable(fit, coef = k, number = Inf, sort.by = "none", confint = TRUE) |>
      as_tibble(rownames = "feature") |>
      transmute(feature,
        coef = k, estimate = logFC, ci_low = CI.L, ci_high = CI.R,
        AveExpr, t, df = fit$df.total, r_equiv = t / sqrt(t^2 + df), P.Value, adj.P.Val
      )
  }) |>
    list_rbind()
}

# Proteins: one dpcDE fit per universe, design and contrast (fit_contrast()).
fit_proteins <- function(design, contrasts) {
  map(set_names(names(quant$universes)), \(universe) {
    y <- protein_elist(quant, universe)
    map(set_names(colnames(contrasts)), \(cn) fit_contrast(y, design, contrasts[, cn]))
  })
}
tidy_proteins <- function(fits) {
  imap(fits, \(by_contrast, universe) {
    imap(by_contrast, \(f, cn) mutate(tidy(f, 1), coef = cn)) |>
      list_rbind() |>
      mutate(universe = universe, .before = 1)
  }) |>
    list_rbind()
}
protein_fits <- fit_proteins(study_design$design, contrasts)
iwalk(protein_fits, \(by_contrast, universe) limma::plotSA(by_contrast[[1]], main = universe))
protein_contrasts <- tidy_proteins(protein_fits) |>
  rename(contrast = coef, logFC = estimate) |>
  left_join(genes, by = "feature") |>
  mutate(pi_score = pi_score(P.Value, logFC)) |>
  relocate(universe, feature, contrast)
iwalk(protein_fits$full, \(f, cn) {
  fdr <- filter(protein_contrasts, universe == "full", contrast == cn)$adj.P.Val
  limma::volcanoplot(f,
    coef = 1, highlight = sum(fdr <= ALPHA),
    names = first_symbol(f$genes$Genes), main = CONTRAST_NAMES[[cn]]
  )
})

protein_associations <- map(PHENOTYPES, \(phenotype) {
  design <- association_design(phenotypes[[phenotype]])
  map(set_names(names(quant$universes)), \(universe) {
    y <- protein_elist(quant, universe)
    f <- limma::eBayes(limpa::dpcDE(y, design, sample.weights = TRUE, plot = FALSE))
    mutate(tidy(f, SLOPES), coef = names(SLOPES)[match(coef, SLOPES)])
  }) |>
    list_rbind(names_to = "universe") |>
    mutate(phenotype = phenotype, .before = 1)
}) |>
  list_rbind() |>
  rename(sex = coef) |>
  left_join(genes, by = "feature")

# Scores, plain limma: one value per mouse, no precision weights. BH within each universe,
# collection and contrast (or phenotype and sex), the family fgsea uses in 03_Enrichment.
score_sets <- list(full = scores$scores$full, mito = scores$scores$mito)
level_of <- \(feature) {
  case_when(
    scores$collection[feature] == "CORUM" ~ "complex",
    scores$collection[feature] == "STRING" ~ "cluster",
    .default = "pathway"
  )
}
fit_scores <- function(fit, coefs) {
  imap(score_sets, \(m, u) {
    tidy(limma::eBayes(fit(m)), coefs) |>
      mutate(
        level = level_of(feature), collection = unname(scores$collection[feature]),
        universe = u, members = unname(scores$members[[u]][feature]), .before = 1
      ) |>
      mutate(adj.P.Val = p.adjust(P.Value, "BH"), .by = c(universe, collection, coef))
  }) |>
    list_rbind()
}
score_contrasts <- fit_scores(
  \(m) limma::contrasts.fit(limma::lmFit(m, study_design$design), contrasts), colnames(contrasts)
) |>
  rename(contrast = coef, logFC = estimate)
score_associations <- map(PHENOTYPES, \(phenotype) {
  design <- association_design(phenotypes[[phenotype]])
  fit_scores(\(m) limma::lmFit(m, design), SLOPES) |>
    mutate(coef = names(SLOPES)[match(coef, SLOPES)], phenotype = phenotype, .before = 1)
}) |>
  list_rbind() |>
  rename(sex = coef) |>
  select(-members)

# Module eigengenes (01_Processing/06_Modules, sv1 already removed) on the same designs, with
# ordinary least-squares t on the residual df and no eBayes: fifteen eigengenes cannot inform a
# prior. BH within each contrast, or each phenotype and sex, over the modules.
modules <- readRDS(output_path("01_Processing", "06_Modules", "modules.rds"))
eigengenes <- t(modules$eigengenes)
ordinary_t <- function(f, coefs) {
  map(coefs, \(k) {
    se <- f$stdev.unscaled[, k] * f$sigma
    margin <- qt(1 - ALPHA / 2, f$df.residual) * se
    p <- 2 * pt(-abs(f$coefficients[, k] / se), f$df.residual)
    tibble(
      module = rownames(f$coefficients), coef = k, estimate = f$coefficients[, k],
      ci_low = estimate - margin, ci_high = estimate + margin, t = estimate / se,
      df = f$df.residual, r_equiv = t / sqrt(t^2 + df), p = p, fdr = p.adjust(p, "BH")
    )
  }) |>
    list_rbind()
}
module_contrasts <- limma::lmFit(eigengenes, study_design$design) |>
  limma::contrasts.fit(contrasts) |>
  ordinary_t(colnames(contrasts)) |>
  rename(contrast = coef)
module_associations <- map(PHENOTYPES, \(phenotype) {
  f <- limma::lmFit(eigengenes, association_design(phenotypes[[phenotype]]))
  mutate(ordinary_t(f, SLOPES),
    coef = names(SLOPES)[match(coef, SLOPES)], phenotype = phenotype, .before = 1
  )
}) |>
  list_rbind() |>
  rename(sex = coef)

# Beside each phenotype association, Pearson r on the normalised values across the sex's ten mice
# and, descriptively, within its five vehicle and five PAS mice.
association_r <- function(m, x) {
  map(set_names(names(SEX_NAMES), SEX_NAMES), \(code) {
    r <- \(keep) cor(t(m[, keep]), x[keep])[, 1]
    in_sex <- targets$sex == code
    tibble(
      feature = rownames(m), r = r(in_sex), r_veh = r(in_sex & targets$treatment == "VEH"),
      r_pas = r(in_sex & targets$treatment == "PAS")
    )
  }) |>
    list_rbind(names_to = "sex")
}
matrices <- c(
  set_names(quant$E_norm, paste0("protein_", names(quant$E_norm))),
  set_names(score_sets, paste0("score_", names(score_sets)))
)
r_associations <- imap(matrices, \(m, name) {
  map(PHENOTYPES, \(trait) mutate(association_r(m, phenotypes[[trait]]), phenotype = trait)) |>
    list_rbind() |>
    mutate(source = name)
}) |>
  list_rbind()
# Score and protein names are unique within their source, so each row takes exactly one r.
protein_r <- \(r) {
  filter(r, str_starts(source, "protein")) |>
    mutate(universe = str_remove(source, "protein_")) |>
    select(-source)
}
score_r <- \(r) select(filter(r, str_starts(source, "score")), -source)
protein_associations <- protein_associations |>
  left_join(protein_r(r_associations), by = c("universe", "phenotype", "sex", "feature"))
score_associations <- score_associations |>
  left_join(score_r(r_associations), by = c("phenotype", "sex", "feature"))

# How far the female and male PAS effects agree, over every full-proteome protein (S1 Figure J).
by_sex <- protein_contrasts |>
  filter(universe == "full", contrast %in% SEX_CONTRASTS) |>
  select(feature, contrast, logFC) |>
  pivot_wider(names_from = contrast, values_from = logFC)
sex_agreement <- map(c(pearson = "pearson", spearman = "spearman"), \(method) {
  test <- cor.test(by_sex[[SEX_CONTRASTS[["female"]]]], by_sex[[SEX_CONTRASTS[["male"]]]],
    method = method, exact = FALSE
  )
  tibble(
    method = method, estimate = unname(test$estimate), p = test$p.value,
    ci_low = if (is.null(test$conf.int)) NA_real_ else test$conf.int[1],
    ci_high = if (is.null(test$conf.int)) NA_real_ else test$conf.int[2]
  )
}) |>
  list_rbind()

# Phenotype effects: PAS against the same sex's vehicle as a % change (Welch t on log values,
# exponentiated), and the treatment-by-sex term on the same log scale as female minus male.
phenotype_long <- phenotypes |>
  select(mouse, treatment, sex, all_of(PHENOTYPES)) |>
  pivot_longer(all_of(PHENOTYPES), names_to = "phenotype") |>
  mutate(treatment = factor(treatment, c("VEH", "PAS")), sex = factor(sex, c("F", "M")))
phenotype_effects <- phenotype_long |>
  reframe(
    broom::tidy(t.test(log(value[treatment == "PAS"]), log(value[treatment == "VEH"]))) |>
      transmute(
        n_pas = sum(treatment == "PAS"), n_veh = sum(treatment == "VEH"),
        pct_change = 100 * (exp(estimate) - 1), ci_low = 100 * (exp(conf.low) - 1),
        ci_high = 100 * (exp(conf.high) - 1), P.Value = p.value
      ),
    .by = c(phenotype, sex)
  )
phenotype_interaction <- phenotype_long |>
  reframe(
    {
      m <- lm(log(value) ~ treatment * sex)
      k <- "treatmentPAS:sexM"
      ci <- confint(m)[k, ]
      tibble(
        pct_female_vs_male = 100 * (exp(-coef(m)[[k]]) - 1),
        ci_low = 100 * (exp(-ci[[2]]) - 1), ci_high = 100 * (exp(-ci[[1]]) - 1),
        P.Value = summary(m)$coefficients[k, "Pr(>|t|)"]
      )
    },
    .by = phenotype
  )

contrast_summary <- bind_rows(
  mutate(protein_contrasts, level = "protein"),
  score_contrasts
) |>
  summarise(
    share_true_effects = if (n() >= PI0_MIN_TESTS) 1 - limma::propTrueNull(P.Value) else NA_real_,
    .by = c(level, universe, contrast)
  )
invisible(dev.off())

saveRDS(
  list(
    protein_contrasts = protein_contrasts, protein_associations = protein_associations,
    score_contrasts = score_contrasts, score_associations = score_associations,
    contrast_summary = contrast_summary, sex_agreement = sex_agreement,
    module_contrasts = module_contrasts, module_associations = module_associations
  ),
  file.path(out$data, "fit.rds")
)
write_workbook(
  list(
    contrast_summary = contrast_summary,
    protein_contrasts = select(protein_contrasts, -genes),
    score_contrasts = rename(score_contrasts, set = feature, size = members),
    score_associations = rename(score_associations, set = feature),
    module_contrasts = rename(module_contrasts, logFC = estimate),
    module_associations = module_associations,
    phenotype_effects = mutate(phenotype_effects, sex = SEX_NAMES[as.character(sex)]),
    phenotype_interaction = phenotype_interaction
  ),
  c(
    str_glue(
      "Per level, universe and contrast: the share of true effects (1 - limma::propTrueNull), ",
      "given at least {PI0_MIN_TESTS} tests."
    ),
    paste(
      "Every protein, universe and contrast: log2 FC with 95% CI, moderated t, df, p, BH FDR,",
      "mice detected per group, Π."
    ),
    paste(
      "Every pathway (GO:BP, Reactome, Hallmark, KEGG, MitoCarta), complex and cluster score:",
      "the three contrasts, BH FDR within universe and collection, measured members (size)."
    ),
    paste(
      "Every score's association with each phenotype per sex: slope, t, p, FDR,",
      "r (pooled, VEH, PAS)."
    ),
    paste(
      "Every module eigengene and comparison contrast: difference (logFC) with 95% CI,",
      "ordinary t, df, r-equivalent, p, BH FDR over modules."
    ),
    "Every module eigengene's association with each phenotype per sex, as for proteins.",
    str_glue(
      "Phenotype effects: PAS ({phenotype_effects$n_pas[1]} mice) vs vehicle ",
      "({phenotype_effects$n_veh[1]}) within sex, % change with 95% CI and Welch p."
    ),
    paste(
      "Interaction (treatment_by_sex) on the log scale: female response relative to male,",
      "% with 95% CI."
    )
  ),
  out$workbook
)
