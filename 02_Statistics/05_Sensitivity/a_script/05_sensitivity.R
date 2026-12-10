# How much the protein results depend on choices made once. The baseline is 01_Fit's full-proteome
# result; each other row changes one choice and refits the three comparison contrasts exactly as
# 01_Fit does (contrastAsCoef, dpcDE, eBayes):
#   detection slope ALT_SLOPES instead of 02_Quantification's (dpcQuant rerun, restricted to the
#   baseline proteins and normalised by the method the full universe chose);
#   measured run depth instead of the surrogate variable, or no adjustment;
#   no per-mouse sample weights;
#   without the re-injected male PAS run (PAS_M1);
#   pellet MitoCarta share added as a covariate;
#   models B and C, the two pellet-content models below.
# Reported per row and contrast: proteins at p <= 0.05, FDR <= 0.10 and FDR <= 0.05, overlap of
# the TOP_N smallest p-values with the baseline, and the p and FDR of every protein at FDR <= 0.10
# in the baseline.
# Models B and C are also fitted in the MitoCarta universe and run through 03_Enrichment's fgsea,
# so each shown set's FDR can be read under A (the main model: group means and sv1), B (group
# means, run depth, MitoCarta share and contractile share) and C (A plus the two shares), the
# covariates z-scored.

source(here::here("00_Setup", "Shared_functions", "helpers.R"))
library(limpa)

ALT_SLOPES <- c(0.5, 1.0)
TOP_N <- 50

out <- stage_paths("02_Statistics", "05_Sensitivity")
filtered <- readRDS(output_path("01_Processing", "01_Filtering", "precursors_filtered.rds"))
quant <- readRDS(output_path("01_Processing", "02_Quantification", "proteins.rds"))
d <- readRDS(output_path("01_Processing", "03_Design", "design.rds"))
gs <- readRDS(output_path("01_Processing", "04_Gene_Sets", "gene_sets.rds"))
fit <- readRDS(output_path("02_Statistics", "01_Fit", "fit.rds"))
pellet <- readRDS(output_path("02_Statistics", "02_Composition", "composition.rds"))$pellet
enr <- readRDS(output_path("02_Statistics", "03_Enrichment", "enrichment.rds"))
targets <- as_tibble(quant$proteins$targets)
stopifnot(identical(pellet$sample_id, targets$sample_id))
run_depth <- run_depth_log2(filtered$run_qc, targets$sample_id)
group_cols <- setdiff(colnames(d$design), "sv1")

ys <- map(set_names(names(quant$universes)), \(u) protein_elist(quant, u))
baseline_y <- ys$full
full_method <- filter(quant$normalization, universe == "full", chosen)$method

requantify <- function(slope) {
  q <- dpcquant_cached(filtered$y, slope, out$data)[rownames(baseline_y), ]
  q$genes <- baseline_y$genes
  q$E <- normalize(q$E, full_method)
  q
}

with_covariate <- \(value) cbind(d$design[, group_cols], covariate = value - mean(value))
slopes <- map(ALT_SLOPES, \(slope) list(y = requantify(slope), design = d$design, weights = TRUE))
variants <- c(
  set_names(slopes, sprintf("slope %.1f", ALT_SLOPES)),
  list(
    `run depth instead of sv1` = list(
      y = baseline_y, design = with_covariate(run_depth), weights = TRUE
    ),
    `no adjustment` = list(y = baseline_y, design = d$design[, group_cols], weights = TRUE),
    `no sample weights` = list(y = baseline_y, design = d$design, weights = FALSE),
    `without PAS_M1` = list(
      y = baseline_y[, targets$sample_id != "PAS_M1"],
      design = d$design[targets$sample_id != "PAS_M1", ], weights = TRUE
    ),
    `pellet share covariate` = list(
      y = baseline_y,
      design = cbind(d$design, mito = pellet$mito_share - mean(pellet$mito_share)),
      weights = TRUE
    )
  )
)

z <- \(x) c(scale(x))
models <- list(
  B = cbind(d$design[, group_cols],
    depth = z(run_depth), mito = z(pellet$mito_share), contractile = z(pellet$contractile_share)
  ),
  C = cbind(d$design, mito = z(pellet$mito_share), contractile = z(pellet$contractile_share))
)

fit_variant <- function(v) {
  map(set_names(COMPARISON_CONTRASTS), \(cn) {
    contrast <- set_names(rep(0, ncol(v$design)), colnames(v$design))
    contrast[group_cols] <- d$contrasts[group_cols, cn]
    f <- fit_contrast(v$y, v$design, contrast, v$weights)
    limma::topTable(f, coef = 1, number = Inf, sort.by = "none") |>
      as_tibble(rownames = "feature") |>
      transmute(
        feature,
        contrast = cn, logFC, se = sqrt(f$s2.post) * f$stdev.unscaled[, 1], t, P.Value,
        adj.P.Val, AveExpr
      )
  }) |>
    list_rbind()
}
genes <- distinct(fit$protein_contrasts, feature, gene)
model_proteins <- imap(models, \(design, m) {
  imap(ys, \(y, u) {
    fit_variant(list(y = y, design = design, weights = TRUE)) |>
      mutate(model = m, universe = u, .before = 1)
  }) |>
    list_rbind()
}) |>
  list_rbind() |>
  left_join(genes, by = "feature")
# The baseline's standard error from its 95% interval (limma's t-based confint).
proteins <- bind_rows(
  filter(fit$protein_contrasts, universe == "full") |>
    mutate(variant = "baseline", se = (ci_high - logFC) / qt(0.975, df)),
  imap(variants, \(v, name) mutate(fit_variant(v), variant = name)) |>
    list_rbind() |>
    left_join(genes, by = "feature"),
  mutate(filter(model_proteins, universe == "full"), variant = paste("model", model))
) |>
  select(variant, feature, contrast, gene, logFC, se, P.Value, adj.P.Val)
results <- select(proteins, -se)

# The models that change the covariates, for the page that shows what adjusting does: every
# protein under each, and each design's terms, columns, rank and residual df.
COVARIATE_MODELS <- c(
  "baseline", "no adjustment", "run depth instead of sv1", "pellet share covariate", "model B",
  "model C"
)
designs <- c(
  list(baseline = d$design), map(variants, "design"),
  set_names(models, paste("model", names(models)))
)[COVARIATE_MODELS]
model_designs <- imap(designs, \(x, name) {
  tibble(
    variant = name, terms = paste(colnames(x), collapse = " + "), columns = ncol(x),
    rank = qr(x)$rank, residual_df = nrow(x) - qr(x)$rank
  )
}) |>
  list_rbind()
covariate_proteins <- filter(proteins, variant %in% COVARIATE_MODELS)

# Model A's fgsea is 03_Enrichment's; B and C rerun it on their own moderated t.
model_fgsea <- model_proteins |>
  nest(.by = c(model, universe, contrast)) |>
  mutate(fgsea = map2(data, universe, \(x, u) {
    fgsea_of(gene_ranks(x), gs$tested[[u]], TEST_WINDOW[[u]], collapse = FALSE) |>
      select(term, NES, p, padj)
  })) |>
  select(-data) |>
  unnest(fgsea) |>
  bind_rows(mutate(select(enr$results, contrast, universe, term, NES, p, padj), model = "A"))
shown <- select(filter(enr$results, shown), contrast, universe, collection, term)
set_fdr <- shown |>
  left_join(
    pivot_wider(select(model_fgsea, model, contrast, universe, term, padj),
      names_from = model, values_from = padj, names_prefix = "fdr_"
    ),
    by = c("contrast", "universe", "term")
  ) |>
  relocate(fdr_A, .before = fdr_B)
set_counts <- model_fgsea |>
  summarise(sets_fdr_le_0.05 = sum(padj <= ALPHA), .by = c(model, contrast, universe)) |>
  arrange(factor(contrast, COMPARISON_CONTRASTS), universe, model)

baseline <- filter(results, variant == "baseline")
top_baseline <- baseline |>
  slice_min(P.Value, n = TOP_N, by = contrast, with_ties = FALSE) |>
  select(contrast, feature)
counts <- results |>
  reframe(tier_counts(P.Value, adj.P.Val), .by = c(variant, contrast)) |>
  left_join(
    results |>
      slice_min(P.Value, n = TOP_N, by = c(variant, contrast), with_ties = FALSE) |>
      semi_join(top_baseline, by = c("contrast", "feature")) |>
      count(variant, contrast, name = "top_shared"),
    by = c("variant", "contrast")
  ) |>
  mutate(variant = factor(variant, unique(results$variant))) |>
  arrange(contrast, variant)
named <- baseline |>
  filter(adj.P.Val <= FDR_LOOSE) |>
  select(contrast, feature) |>
  inner_join(results, by = c("contrast", "feature")) |>
  select(variant, contrast, feature, gene, logFC, P.Value, adj.P.Val)

open_report(out)
par(mar = c(10, 4, 2, 1))
barplot(t(xtabs(p_le_0.05 ~ variant + contrast, counts)),
  beside = TRUE, las = 2, legend.text = TRUE, ylab = "p <= 0.05"
)
invisible(dev.off())

saveRDS(
  list(
    counts = counts, named = named, top_n = TOP_N,
    model_fgsea = model_fgsea, set_fdr = set_fdr, set_counts = set_counts,
    model_designs = model_designs, covariate_proteins = covariate_proteins
  ),
  file.path(out$data, "sensitivity.rds")
)
write_workbook(
  list(
    counts = select(counts, -tests), named = named, set_fdr = set_fdr, set_counts = set_counts,
    model_designs = model_designs, covariate_proteins = covariate_proteins
  ),
  c(
    str_glue(
      "Per variant and contrast, of the {nrow(baseline_y)} full-proteome proteins: proteins at ",
      "p <= 0.05, FDR <= 0.10, FDR <= 0.05, and how many of the baseline's {TOP_N} smallest ",
      "p-values stay in the variant's {TOP_N} smallest."
    ),
    "Every protein at FDR <= 0.10 in the baseline: log2 FC, p and FDR under each variant.",
    "Every set 03_Enrichment shows: fgsea FDR under models A, B and C.",
    "Per model, contrast and universe: sets at FDR <= 0.05.",
    "Each model that changes the covariates: its terms, columns, rank and residual df.",
    "Every full-proteome protein under each of those models: log2 FC, standard error, p and FDR."
  ),
  out$workbook
)
