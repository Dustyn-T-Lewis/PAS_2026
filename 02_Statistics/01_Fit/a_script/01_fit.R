# Every model the later steps read, fitted once on all mice on 01_Processing/03_Design's design:
# proteins by limpa's dpcDE per universe, scores by limma and module eigengenes by least squares,
# each with the five contrasts and a per-sex association with each phenotype. The association
# asks whether a feature tracks the phenotype among mice given the same treatment.

source(here::here("00_Setup", "Shared_functions", "helpers.R"))
library(limpa)

out <- stage_paths("02_Statistics", "01_Fit")
inputs <- c(
  proteins = output_path("01_Processing", "02_Quantification", "proteins.rds"),
  design = output_path("01_Processing", "03_Design", "design.rds"),
  scores = output_path("01_Processing", "05_Scores", "scores.rds"),
  modules = output_path("01_Processing", "06_Modules", "modules.rds"),
  gene_sets = output_path("01_Processing", "04_Gene_Sets", "gene_sets.rds"),
  phenotypes = input_path("phenotypes.xlsx")
)
quant <- readRDS(inputs[["proteins"]])
d <- readRDS(inputs[["design"]])
sc <- readRDS(inputs[["scores"]])
gs <- readRDS(inputs[["gene_sets"]])
targets <- quant$proteins$targets
ph <- readxl::read_excel(inputs[["phenotypes"]], "phenotypes") |>
  select(mouse, sample_label, treatment, sex, group, all_of(PHENOTYPES))
ph <- ph[match(targets$mouse, ph$mouse), ]
female <- as.numeric(targets$sex == "F")
group_design <- model.matrix(~ 0 + group, targets)
sv1 <- d$design[, "sv1"]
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

# The phenotype design: a mean per group, the z-scored phenotype's slope within each sex and sv1
# within each sex.
association_design <- function(x) {
  z <- as.numeric(scale(x))
  cbind(group_design,
    slope_F = z * female, slope_M = z * (1 - female),
    sv1_F = sv1 * female, sv1_M = sv1 * (1 - female)
  )
}
slope_contrasts <- \(design) limma::makeContrasts(female = slope_F, male = slope_M, levels = design)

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

# Proteins: one dpcDE fit per universe, design and contrast. contrasts.fit() takes the correlation
# between coefficients as common to all proteins, which is exact only for an orthogonal design or
# equal weights (limma's help page); limpa's weights differ by protein and the surrogate variable
# makes the design non-orthogonal. So each contrast is refitted as the first coefficient of an
# equivalent design (limma::contrastAsCoef): the fitted values and weights are unchanged and the
# contrast's standard error is exact.
fit_proteins <- function(design, contrasts) {
  map(set_names(names(quant$universes)), \(universe) {
    y <- protein_elist(quant, universe)
    map(set_names(colnames(contrasts)), \(cn) {
      reparametrised <- limma::contrastAsCoef(design, contrasts[, cn])$design
      limma::eBayes(dpcDE(y, reparametrised, sample.weights = TRUE, plot = FALSE))
    })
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
protein_fits <- fit_proteins(d$design, d$contrasts)
# Two calibrated companions to Π, kept as columns: TREAT tests for a change beyond 1.2-fold either
# way, |log2 FC| > log2(1.2) (McCarthy & Smyth 2009); ashr shrinks each fold change by its
# standard error and gives the local false sign rate, the probability that the direction is wrong
# (Stephens 2017).
TREAT_LFC <- log2(1.2)
treat_tables <- imap(protein_fits, \(by_contrast, universe) {
  imap(by_contrast, \(f, cn) {
    limma::topTreat(limma::treat(f, lfc = TREAT_LFC), coef = 1, number = Inf, sort.by = "none") |>
      as_tibble(rownames = "feature") |>
      transmute(
        universe = universe, feature, contrast = cn, treat_p = P.Value, treat_fdr = adj.P.Val
      )
  }) |>
    list_rbind()
}) |>
  list_rbind()
shrink <- function(x) {
  fit <- ashr::ash(x$logFC, x$logFC / x$t, df = median(x$df), mixcompdist = "halfuniform")
  mutate(x, logFC_shrunk = ashr::get_pm(fit), lfsr = ashr::get_lfsr(fit))
}
protein_contrasts <- tidy_proteins(protein_fits) |>
  rename(contrast = coef, logFC = estimate) |>
  left_join(genes, by = "feature") |>
  mutate(pi_score = pi_score(P.Value, logFC)) |>
  left_join(treat_tables, by = c("universe", "feature", "contrast")) |>
  group_by(universe, contrast) |>
  group_modify(\(x, key) shrink(x)) |>
  ungroup() |>
  relocate(universe, feature, contrast)

protein_associations <- map(PHENOTYPES, \(phenotype) {
  design <- association_design(ph[[phenotype]])
  fits <- fit_proteins(design, slope_contrasts(design))
  mutate(tidy_proteins(fits), phenotype = phenotype, .before = 1)
}) |>
  list_rbind() |>
  rename(sex = coef) |>
  left_join(genes, by = "feature")

# Scores, plain limma: one value per mouse, no precision weights.
score_sets <- list(full = sc$scores$full, mito = sc$scores$mito)
level_of <- \(feature) {
  case_when(
    sc$collection[feature] == "CORUM" ~ "complex",
    sc$collection[feature] == "STRING" ~ "cluster",
    .default = "pathway"
  )
}
fit_scores <- function(design, contrasts, coefs) {
  imap(score_sets, \(m, universe) {
    f <- limma::contrasts.fit(limma::lmFit(m, design), contrasts)
    tidy(limma::eBayes(f), coefs) |>
      mutate(
        level = level_of(feature), collection = unname(sc$collection[feature]),
        universe = universe, .before = 1
      )
  }) |>
    list_rbind()
}
score_contrasts <- fit_scores(d$design, d$contrasts, CONTRASTS) |>
  rename(contrast = coef, logFC = estimate)
score_associations <- map(PHENOTYPES, \(phenotype) {
  design <- association_design(ph[[phenotype]])
  fit_scores(design, slope_contrasts(design), c("female", "male")) |>
    mutate(phenotype = phenotype, .before = 1)
}) |>
  list_rbind() |>
  rename(sex = coef)

# Module eigengenes (01_Processing/06_Modules, sv1 already removed) on the same designs, with
# ordinary least-squares t on the residual df and no eBayes: fifteen eigengenes cannot inform a
# prior. BH within each contrast, or each phenotype and sex, over the modules.
modules <- readRDS(inputs[["modules"]])
stopifnot(identical(rownames(modules$eigengenes), targets$sample_id))
eigengenes <- t(modules$eigengenes)
ordinary_t <- function(design, contrasts) {
  f <- limma::contrasts.fit(limma::lmFit(eigengenes, design), contrasts)
  map(colnames(contrasts), \(k) {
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
module_contrasts <- ordinary_t(d$design, d$contrasts[, COMPARISON_CONTRASTS]) |>
  rename(contrast = coef)
module_associations <- map(PHENOTYPES, \(phenotype) {
  design <- association_design(ph[[phenotype]])
  mutate(ordinary_t(design, slope_contrasts(design)), phenotype = phenotype, .before = 1)
}) |>
  list_rbind() |>
  rename(sex = coef)

# Effect sizes beside every test, as Pearson r on the normalised values. For a two-group contrast,
# r with group membership (the group weighted +1 = 1), the r-equivalent of a two-group t; empty for
# the interaction, which weights four groups. For a phenotype association, r across the sex's ten
# mice and, descriptively, within its five vehicle and five PAS mice.
group_r <- function(m, contrast) {
  w <- d$contrasts[setdiff(rownames(d$contrasts), "sv1"), contrast]
  g <- c(names(w)[w == 1], names(w)[w == -1])
  if (sum(w != 0) != 2) {
    return(tibble(feature = rownames(m), r_group = NA_real_))
  }
  keep <- targets$group %in% g
  first <- as.numeric(targets$group[keep] == g[1])
  tibble(feature = rownames(m), r_group = cor(t(m[, keep]), first)[, 1])
}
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
r_groups <- imap(matrices, \(m, name) {
  map(CONTRASTS, \(cn) mutate(group_r(m, cn), contrast = cn)) |>
    list_rbind() |>
    mutate(source = name)
}) |>
  list_rbind()
r_associations <- imap(matrices, \(m, name) {
  map(PHENOTYPES, \(ph_name) mutate(association_r(m, ph[[ph_name]]), phenotype = ph_name)) |>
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
join_r <- \(x, y, by, relationship = "one-to-one") {
  left_join(x, y, by = by, relationship = relationship, unmatched = "error")
}
protein_contrasts <- protein_contrasts |>
  join_r(protein_r(r_groups), c("universe", "contrast", "feature"))
score_contrasts <- join_r(score_contrasts, score_r(r_groups), c("contrast", "feature"))

# Each scored set's measured members: its genes among the universe's proteins, the genes singscore
# ranks in 05_Scores.
score_members <- imap(quant$E_norm, \(E, universe) {
  measured <- genes$gene[match(rownames(E), genes$feature)]
  sets <- if (universe == "full") c(gs$tested$full, gs$complexes, gs$clusters) else gs$tested$mito
  map(unlist(unname(sets), recursive = FALSE), intersect, measured)
})
# The sets each contrast shows (rows sharing contrast and universe are one test): those at
# singscore p <= ALPHA, grouped by measured members and picked by representative_sets(), as
# 03_Enrichment picks among fgsea sets at FDR.
called <- score_contrasts |>
  filter(P.Value <= ALPHA) |>
  mutate(
    representative_sets(score_members[[universe[1]]][feature], P.Value),
    .by = c(contrast, universe)
  )
score_contrasts <- score_contrasts |>
  mutate(members = lengths(map2(universe, feature, \(u, f) score_members[[u]][[f]]))) |>
  left_join(
    select(called, contrast, universe, feature, overlap_group, shown),
    by = c("contrast", "universe", "feature")
  ) |>
  mutate(shown = coalesce(shown, FALSE))
protein_associations <- protein_associations |>
  join_r(protein_r(r_associations), c("universe", "phenotype", "sex", "feature"))
score_associations <- score_associations |>
  join_r(score_r(r_associations), c("phenotype", "sex", "feature"))

# Phenotype effects: PAS against the same sex's vehicle as a % change (Welch t on log values,
# exponentiated), and the treatment-by-sex term on the same log scale as female minus male.
phenotype_long <- ph |>
  select(mouse, treatment, sex, all_of(PHENOTYPES)) |>
  pivot_longer(all_of(PHENOTYPES), names_to = "phenotype") |>
  mutate(treatment = factor(treatment, c("VEH", "PAS")), sex = factor(sex, c("F", "M")))
phenotype_effects <- phenotype_long |>
  reframe(
    {
      w <- t.test(log(value[treatment == "PAS"]), log(value[treatment == "VEH"]))
      tibble(
        n_pas = sum(treatment == "PAS"), n_veh = sum(treatment == "VEH"),
        pct_change = 100 * (exp(unname(diff(rev(w$estimate)))) - 1),
        ci_low = 100 * (exp(w$conf.int[1]) - 1), ci_high = 100 * (exp(w$conf.int[2]) - 1),
        P.Value = w$p.value
      )
    },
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
  reframe(
    tier_counts(P.Value, adj.P.Val, pi_score),
    share_true_effects = if (n() >= PI0_MIN_TESTS) 1 - limma::propTrueNull(P.Value) else NA_real_,
    .by = c(level, universe, contrast)
  )
association_summary <- protein_associations |>
  mutate(level = "protein") |>
  bind_rows(score_associations) |>
  reframe(tier_counts(P.Value, adj.P.Val), .by = c(level, universe, phenotype, sex))

sa_page <- \(universe) \() limma::plotSA(protein_fits[[universe]][[1]], main = universe)
volcano <- \(cn) {
  \() {
    f <- protein_fits$full[[cn]]
    fdr <- filter(protein_contrasts, universe == "full", contrast == cn)$adj.P.Val
    limma::volcanoplot(f,
      coef = 1, highlight = sum(fdr <= ALPHA),
      names = first_symbol(f$genes$Genes), main = CONTRAST_LABELS[[cn]]
    )
  }
}
plot_index <- preview_pdf(file.path(out$reports, "01_fit.pdf"), c(
  list(
    "protein variance against abundance, full proteome" = sa_page("full"),
    "protein variance against abundance, MitoCarta" = sa_page("mito")
  ),
  set_names(
    map(COMPARISON_CONTRASTS, volcano), paste("volcano,", CONTRAST_LABELS[COMPARISON_CONTRASTS])
  )
))

saveRDS(
  list(
    protein_contrasts = protein_contrasts, protein_associations = protein_associations,
    score_contrasts = score_contrasts, score_associations = score_associations,
    phenotype_effects = phenotype_effects, phenotype_interaction = phenotype_interaction,
    contrast_summary = contrast_summary,
    module_contrasts = module_contrasts, module_associations = module_associations,
    E_norm = quant$E_norm, scores = score_sets, targets = targets, phenotypes = ph,
    pct_mito = quant$pct_mito
  ),
  file.path(out$data, "fit.rds")
)
write_workbook(
  list(
    contrast_summary = contrast_summary, association_summary = association_summary,
    protein_contrasts = select(protein_contrasts, -genes),
    protein_associations = select(protein_associations, -genes),
    score_contrasts = rename(score_contrasts, set = feature, size = members),
    score_associations = rename(score_associations, set = feature),
    module_contrasts = rename(module_contrasts, logFC = estimate),
    module_associations = module_associations,
    phenotype_effects = mutate(phenotype_effects, sex = SEX_NAMES[as.character(sex)]),
    phenotype_interaction = phenotype_interaction,
    plot_index = plot_index
  ),
  c(
    "Per level, universe and contrast: p ≤ 0.05, Π ≤ 0.05, FDR tiers, true-effect share.",
    "Per level, universe, phenotype and sex: p ≤ 0.05, FDR tiers.",
    paste(
      "Every protein, universe and contrast: log2 FC with 95% CI, moderated t, df, p, BH FDR,",
      "mice detected per group, Π, TREAT p and FDR for a change beyond 1.2-fold, ashr shrunken",
      "log2 FC and local false sign rate, r with group."
    ),
    paste(
      "Every protein's association with each phenotype per sex, group means fitted: slope",
      "(log2 per SD across all 20 mice), t, p, FDR, mice detected per group, r (pooled, VEH,",
      "PAS)."
    ),
    paste(
      "Every pathway (GO:BP, Reactome, Hallmark, KEGG, MitoCarta), complex and cluster score:",
      "the five contrasts, r with group, measured members (size), and the overlap group and shown",
      "flag (one set per group of overlapping sets at p ≤ 0.05)."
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
    ),
    "Which PDF page shows what."
  ),
  out$workbook
)

filter(contrast_summary, level == "protein", universe == "full")
tibble(
  phenotype_rows_matched = sum(!is.na(ph$mouse)), phenotype_na = sum(is.na(ph[PHENOTYPES])),
  phenotype_le_0 = sum(ph[PHENOTYPES] <= 0, na.rm = TRUE)
)
