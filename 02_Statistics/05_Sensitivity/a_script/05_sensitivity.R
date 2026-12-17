# How much the protein results depend on choices made once. The baseline is 01_Fit's full-proteome
# result; each other row changes one choice and refits the three comparison contrasts exactly as
# 01_Fit does (contrastAsCoef, dpcDE, eBayes):
#   detection slope ALT_SLOPES instead of 02_Quantification's (dpcQuant rerun, restricted to the
#   baseline proteins);
#   median, quantile or cyclic loess normalisation instead of DIA-NN's alone;
#   measured run depth instead of the surrogate variable, or no adjustment;
#   no per-mouse sample weights;
#   without the re-injected male PAS run;
#   the pellet's MitoCarta share added, or its MitoCarta and contractile shares (the composition
#   model).
# Reported per row and contrast: proteins at p <= 0.05, FDR <= 0.10 and FDR <= 0.05, overlap of
# the TOP_N smallest p-values with the baseline, and the p and FDR of every protein at FDR <= 0.10
# in the baseline. The composition model is also fitted in the MitoCarta universe and run through
# 03_Enrichment's fgsea, so each set's FDR can be read under the main and the composition model.

source(here::here("00_Setup", "Shared_functions", "helpers.R"))
library(limpa)

ALT_SLOPES <- c(0.5, 1.0)
NORMALISATIONS <- c(median = "median", quantile = "quantile", `cyclic loess` = "cyclicloess")
REINJECTED <- "PAS_M1"
TOP_N <- 50

out <- stage_paths("02_Statistics", "05_Sensitivity")
filtered <- readRDS(output_path("01_Processing", "01_Filtering", "precursors_filtered.rds"))
quant <- readRDS(output_path("01_Processing", "02_Quantification", "proteins.rds"))
study_design <- readRDS(output_path("01_Processing", "03_Design", "design.rds"))
gene_sets <- readRDS(output_path("01_Processing", "04_Gene_Sets", "gene_sets.rds"))
fit <- readRDS(output_path("02_Statistics", "01_Fit", "fit.rds"))
pellet <- readRDS(output_path("02_Statistics", "02_Composition", "composition.rds"))$pellet
enrichment <- readRDS(output_path("02_Statistics", "03_Enrichment", "enrichment.rds"))
targets <- quant$proteins$targets
group_cols <- setdiff(colnames(study_design$design), "sv1")
groups <- study_design$design[, group_cols]
universe_elists <- map(set_names(names(quant$universes)), \(u) protein_elist(quant, u))
baseline_y <- universe_elists$full

requantify <- function(slope) {
  requantified <- dpcquant_cached(filtered$y, slope, out$data)[rownames(baseline_y), ]
  requantified$genes <- baseline_y$genes
  requantified
}
renormalise <- function(method) {
  y <- baseline_y
  y$E <- normalise_columns(y$E, method)
  y
}
variant <- \(y = baseline_y, design = study_design$design, weights = TRUE) {
  list(y = y, design = design, weights = weights)
}
kept <- targets$sample_id != REINJECTED
composition <- cbind(
  study_design$design,
  mito_share = pellet$mito_share, contractile_share = pellet$contractile_share
)
variants <- c(
  set_names(map(ALT_SLOPES, \(s) variant(requantify(s))), sprintf("slope %.1f", ALT_SLOPES)),
  set_names(map(NORMALISATIONS, \(m) variant(renormalise(m))), paste(
    names(NORMALISATIONS),
    "normalisation"
  )),
  list(
    `run depth instead of sv1` = variant(
      design = cbind(groups, depth = study_design$surrogate$run_depth_log2)
    ),
    `no adjustment` = variant(design = groups),
    `no sample weights` = variant(weights = FALSE),
    `without M PAS mouse 1` = variant(baseline_y[, kept], study_design$design[kept, ]),
    `MitoCarta share added` = variant(
      design = cbind(study_design$design, mito_share = pellet$mito_share)
    ),
    `composition shares added` = variant(design = composition)
  )
)

fit_variant <- function(v) {
  map(set_names(COMPARISON_CONTRASTS), \(cn) {
    contrast <- set_names(rep(0, ncol(v$design)), colnames(v$design))
    contrast[group_cols] <- study_design$contrasts[group_cols, cn]
    f <- fit_contrast(v$y, v$design, contrast, v$weights)
    limma::topTable(f, coef = 1, number = Inf, sort.by = "none") |>
      as_tibble(rownames = "feature") |>
      transmute(feature, contrast = cn, logFC, t, P.Value, adj.P.Val, AveExpr)
  }) |>
    list_rbind()
}
genes <- distinct(fit$protein_contrasts, feature, gene)
results <- bind_rows(
  mutate(filter(fit$protein_contrasts, universe == "full"), variant = "baseline"),
  list_rbind(imap(variants, \(v, name) mutate(fit_variant(v), variant = name))) |>
    left_join(genes, by = "feature")
) |>
  select(variant, feature, contrast, gene, logFC, t, P.Value, adj.P.Val)

# The models that differ only in their covariates: what each adds to the group means, its
# residual df, the median standard error of log2 FC and the Spearman correlation of log2 FC with
# the baseline, per contrast.
COMPARED <- c(
  "baseline", "no adjustment", "run depth instead of sv1", "MitoCarta share added",
  "composition shares added"
)
designs <- c(list(baseline = study_design$design), map(variants, "design"))[COMPARED]
models <- results |>
  filter(variant %in% COMPARED) |>
  left_join(
    select(filter(results, variant == "baseline"), feature, contrast, baseline = logFC),
    by = c("feature", "contrast")
  ) |>
  summarise(
    median_se = median(logFC / t), rho = cor(logFC, baseline, method = "spearman"),
    .by = c(variant, contrast)
  ) |>
  left_join(
    imap(designs, \(x, name) {
      tibble(
        variant = name, covariates = paste(setdiff(colnames(x), group_cols), collapse = " + "),
        residual_df = nrow(x) - qr(x)$rank
      )
    }) |>
      list_rbind(),
    by = "variant"
  ) |>
  relocate(covariates, residual_df, .after = variant)

# The main model's fgsea is 03_Enrichment's; the composition model reruns it on its own t.
model_fgsea <- imap(universe_elists, \(y, u) {
  fit_variant(variant(y, composition)) |>
    left_join(genes, by = "feature") |>
    nest(.by = contrast) |>
    mutate(fgsea = map(data, \(x) {
      select(
        fgsea_of(gene_ranks(x), gene_sets$tested[[u]], TEST_WINDOW[[u]], collapse = FALSE),
        term, NES, p, padj
      )
    })) |>
    select(-data) |>
    unnest(fgsea) |>
    mutate(universe = u)
}) |>
  list_rbind() |>
  mutate(model = "composition") |>
  bind_rows(
    mutate(select(enrichment$results, contrast, universe, term, NES, p, padj), model = "main")
  )
set_counts <- model_fgsea |>
  summarise(sets_fdr_le_0.05 = sum(padj <= ALPHA), .by = c(model, contrast, universe)) |>
  arrange(factor(contrast, COMPARISON_CONTRASTS), universe, desc(model))

top_baseline <- results |>
  filter(variant == "baseline") |>
  slice_min(P.Value, n = TOP_N, by = contrast, with_ties = FALSE) |>
  select(contrast, feature)
counts <- results |>
  summarise(
    tests = n(), p_le_0.05 = sum(P.Value <= ALPHA), fdr_le_0.10 = sum(adj.P.Val <= FDR_LOOSE),
    fdr_le_0.05 = sum(adj.P.Val <= ALPHA), .by = c(variant, contrast)
  ) |>
  left_join(
    results |>
      slice_min(P.Value, n = TOP_N, by = c(variant, contrast), with_ties = FALSE) |>
      semi_join(top_baseline, by = c("contrast", "feature")) |>
      count(variant, contrast, name = "top_shared"),
    by = c("variant", "contrast")
  ) |>
  mutate(variant = factor(variant, unique(results$variant))) |>
  arrange(contrast, variant)
named <- results |>
  filter(variant == "baseline", adj.P.Val <= FDR_LOOSE) |>
  select(contrast, feature) |>
  inner_join(results, by = c("contrast", "feature")) |>
  select(variant, contrast, feature, gene, logFC, P.Value, adj.P.Val)

open_report(out)
par(mar = c(12, 4, 2, 1))
barplot(t(xtabs(p_le_0.05 ~ variant + contrast, counts)),
  beside = TRUE, las = 2, legend.text = TRUE, ylab = "p <= 0.05"
)
invisible(dev.off())

saveRDS(
  list(
    counts = counts, named = named, top_n = TOP_N, models = models, model_fgsea = model_fgsea,
    set_counts = set_counts
  ),
  file.path(out$data, "sensitivity.rds")
)
write_workbook(
  list(counts = select(counts, -tests), named = named, models = models, set_counts = set_counts),
  c(
    str_glue(
      "Per variant and contrast, of the {nrow(baseline_y)} full-proteome proteins: proteins at ",
      "p <= 0.05, FDR <= 0.10, FDR <= 0.05, and how many of the baseline's {TOP_N} smallest ",
      "p-values stay in the variant's {TOP_N} smallest."
    ),
    "Every protein at FDR <= 0.10 in the baseline: log2 FC, p and FDR under each variant.",
    paste(
      "Each model that changes the covariates: what it adds to the group means, residual df,",
      "median standard error of log2 FC and Spearman rho of log2 FC with the baseline."
    ),
    "Per model (main, composition), contrast and universe: fgsea sets at FDR <= 0.05."
  ),
  out$workbook
)
