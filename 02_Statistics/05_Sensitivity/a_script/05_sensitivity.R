# How much the protein results depend on choices made once. Each row changes one choice from the
# baseline and refits the three comparison contrasts in the full proteome exactly as 01_Fit does
# (contrastAsCoef, dpcDE, eBayes):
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
inputs <- c(
  precursors = output_path("01_Processing", "01_Filtering", "precursors_filtered.rds"),
  proteins = output_path("01_Processing", "02_Quantification", "proteins.rds"),
  design = output_path("01_Processing", "03_Design", "design.rds"),
  gene_sets = output_path("01_Processing", "04_Gene_Sets", "gene_sets.rds"),
  fit = output_path("02_Statistics", "01_Fit", "fit.rds"),
  composition = output_path("02_Statistics", "02_Composition", "composition.rds"),
  enrichment = output_path("02_Statistics", "03_Enrichment", "enrichment.rds")
)
filtered <- readRDS(inputs[["precursors"]])
quant <- readRDS(inputs[["proteins"]])
d <- readRDS(inputs[["design"]])
gs <- readRDS(inputs[["gene_sets"]])
fit <- readRDS(inputs[["fit"]])
pellet <- readRDS(inputs[["composition"]])$pellet
enr <- readRDS(inputs[["enrichment"]])
targets <- as_tibble(quant$proteins$targets)
stopifnot(identical(pellet$sample_id, targets$sample_id))
run_depth <- run_depth_log2(filtered$run_qc, targets$sample_id)
group_cols <- setdiff(colnames(d$design), "sv1")

ys <- map(set_names(names(quant$universes)), \(u) protein_elist(quant, u))
baseline_y <- ys$full
full_method <- filter(quant$normalization, universe == "full", chosen)$method

requantify <- function(slope) {
  q <- dpcquant_cached(filtered$y, slope, dpcquant_cache(out$data, slope))[rownames(baseline_y), ]
  q$genes <- baseline_y$genes
  q$E <- normalize(q$E, full_method)
  q
}

with_covariate <- \(value) cbind(d$design[, group_cols], covariate = value - mean(value))
slopes <- map(ALT_SLOPES, \(slope) list(y = requantify(slope), design = d$design, weights = TRUE))
variants <- c(
  list(baseline = list(y = baseline_y, design = d$design, weights = TRUE)),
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
    reparametrised <- limma::contrastAsCoef(v$design, contrast)$design
    f <- limma::eBayes(dpcDE(v$y, reparametrised, sample.weights = v$weights, plot = FALSE))
    limma::topTable(f, coef = 1, number = Inf, sort.by = "none") |>
      as_tibble(rownames = "feature") |>
      transmute(feature, contrast = cn, logFC, t, P.Value, adj.P.Val, AveExpr)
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
results <- imap(variants, \(v, name) mutate(fit_variant(v), variant = name, .before = 1)) |>
  list_rbind() |>
  left_join(genes, by = "feature") |>
  bind_rows(
    model_proteins |>
      filter(universe == "full") |>
      mutate(variant = paste("model", model), .keep = "unused") |>
      select(-universe)
  ) |>
  select(variant, feature, contrast, gene, logFC, P.Value, adj.P.Val)

# Model A's fgsea is 03_Enrichment's; B and C rerun it on their own moderated t.
model_fgsea <- model_proteins |>
  nest(.by = c(model, universe, contrast)) |>
  mutate(fgsea = pmap(list(data, universe, contrast), \(x, u, cn) {
    fgsea_of(protein_da(mutate(x, contrast = cn)), gs$tested[[u]], TEST_WINDOW[[u]]) |>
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
  relocate(fdr_A, .before = fdr_B) |>
  mutate(holds_B = fdr_B <= ALPHA, holds_C = fdr_C <= ALPHA)
set_counts <- model_fgsea |>
  left_join(mutate(shown, shown = TRUE), by = c("contrast", "universe", "term")) |>
  summarise(
    sets_fdr_le_0.05 = sum(padj <= ALPHA),
    shown_fdr_le_0.05 = sum(padj <= ALPHA & coalesce(shown, FALSE)),
    .by = c(model, contrast, universe)
  ) |>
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
  mutate(variant = factor(variant, c(names(variants), paste("model", names(models))))) |>
  arrange(contrast, variant)
named <- baseline |>
  filter(adj.P.Val <= FDR_LOOSE) |>
  select(contrast, feature) |>
  inner_join(results, by = c("contrast", "feature")) |>
  select(variant, contrast, feature, gene, logFC, P.Value, adj.P.Val)
# The baseline row refits 01_Fit's model, so its p-values should match 01_Fit's.
baseline_vs_fit <- fit$protein_contrasts |>
  filter(universe == "full", contrast %in% COMPARISON_CONTRASTS) |>
  select(contrast, feature, fit_p = P.Value) |>
  inner_join(baseline, by = c("contrast", "feature")) |>
  summarise(max_abs_p_difference = max(abs(fit_p - P.Value)))

plot_index <- preview_pdf(file.path(out$reports, "05_sensitivity.pdf"), list(
  "proteins at p <= 0.05 per variant and contrast" = \() {
    m <- xtabs(p_le_0.05 ~ variant + contrast, counts)
    par(mar = c(10, 4, 2, 1))
    barplot(t(m), beside = TRUE, las = 2, legend.text = colnames(m), ylab = "p <= 0.05")
  }
))

saveRDS(
  list(
    counts = counts, named = named, top_n = TOP_N, model_designs = models,
    model_fgsea = model_fgsea, set_fdr = set_fdr, set_counts = set_counts
  ),
  file.path(out$data, "sensitivity.rds")
)
write_workbook(
  list(
    counts = select(counts, -tests), named = named, set_fdr = set_fdr,
    set_counts = set_counts, plot_index = plot_index
  ),
  c(
    str_glue(
      "Per variant and contrast, of the {nrow(baseline_y)} full-proteome proteins: proteins at ",
      "p <= 0.05, FDR <= 0.10, FDR <= 0.05, and how many of the baseline's {TOP_N} smallest ",
      "p-values stay in the variant's {TOP_N} smallest."
    ),
    "Every protein at FDR <= 0.10 in the baseline: log2 FC, p and FDR under each variant.",
    paste(
      "Every set 03_Enrichment shows: fgsea FDR under models A, B and C, and whether it stays at",
      "FDR <= 0.05 under B and under C."
    ),
    "Per model, contrast and universe: sets at FDR <= 0.05, and shown sets still at FDR <= 0.05.",
    "Which PDF page shows what."
  ),
  out$workbook
)

baseline_vs_fit
counts
set_counts
