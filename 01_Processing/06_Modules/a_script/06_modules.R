# Co-abundance modules by WGCNA on the full proteome with sv1 removed (limma::removeBatchEffect,
# group means kept), so run depth cannot build a module. Modules are found on that matrix centred
# within each group, so co-variation between mice of one group defines them and no group
# difference can; eigengenes are scored on the uncentred matrix, so 02_Statistics/01_Fit can test
# group differences on them. Signed network, bicor, minimum module size 30, merge at 0.25,
# deepSplit 2, PAM stage. Each eigengene is checked against sv1, run depth, the MitoCarta share
# and the contractile score within group, and each module's stability is read off rebuilds on
# subsamples.

source(here::here("00_Setup", "Shared_functions", "helpers.R"))
library(WGCNA)
disableWGCNAThreads()

out <- stage_paths("01_Processing", "06_Modules")
inputs <- c(
  proteins = output_path("01_Processing", "02_Quantification", "proteins.rds"),
  design = output_path("01_Processing", "03_Design", "design.rds"),
  gene_sets = output_path("01_Processing", "04_Gene_Sets", "gene_sets.rds")
)
RSQ_CUT <- 0.85
# WGCNA FAQ (horvath.genetics.ucla.edu/html/CoexpressionNetwork/Rpackages/WGCNA/faq.html, item 6):
# when no power reaches the scale-free cut, a signed network of 20 to 30 samples takes 16.
FAQ_POWER <- 16
POWERS <- c(1:20, seq(22, 30, 2))
MIN_SIZE <- 30
MERGE <- 0.25
BICOR <- list(maxPOutliers = 0.05, pearsonFallback = "individual")
# signedKME() takes the same options as text.
BICOR_TEXT <- toString(imap_chr(BICOR, \(v, k) paste(k, "=", deparse(v))))
# Stability: N_DRAWS rebuilds on PER_GROUP mice per group; a module re-forms in a draw when its
# best match there has Jaccard >= REFORM.
N_DRAWS <- 50
PER_GROUP <- 4
REFORM <- 0.5

quant <- readRDS(inputs[["proteins"]])
d <- readRDS(inputs[["design"]])
gs <- readRDS(inputs[["gene_sets"]])
targets <- quant$proteins$targets
E <- quant$E_norm$full[, targets$sample_id]
stopifnot(
  identical(rownames(d$design), targets$sample_id),
  identical(d$surrogate$sample_id, targets$sample_id)
)

sv1 <- d$design[, "sv1"]
adjusted <- limma::removeBatchEffect(E,
  covariates = sv1, design = model.matrix(~ 0 + group, targets)
)
# WGCNA takes mice in rows.
centre <- \(x, group) t(within_group(x, group))
centred <- centre(adjusted, targets$group)

build <- function(x, power) {
  net <- blockwiseModules(x,
    power = power, networkType = "signed", TOMType = "signed", corType = "bicor",
    maxPOutliers = BICOR$maxPOutliers, pearsonFallback = BICOR$pearsonFallback,
    minModuleSize = MIN_SIZE, mergeCutHeight = MERGE, deepSplit = 2, pamStage = TRUE,
    pamRespectsDendro = TRUE, maxBlockSize = 2500, numericLabels = FALSE, randomSeed = SEED,
    verbose = 0
  )
  set_names(net$colors, colnames(x))
}

# Soft power on the centred matrix, and on normal noise of the same shape centred the same way,
# to show how far the fit climbs with no structure. pickSoftThreshold prints its table whatever
# verbose says.
fit_indices <- function(x) {
  invisible(capture.output(
    s <- pickSoftThreshold(x,
      powerVector = POWERS, networkType = "signed", corFnc = "bicor", corOptions = BICOR,
      RsquaredCut = RSQ_CUT, verbose = 0
    )
  ))
  tibble(
    power = s$fitIndices$Power, signed_r2 = -sign(s$fitIndices$slope) * s$fitIndices$SFT.R.sq,
    mean_k = s$fitIndices$mean.k.
  )
}
set.seed(SEED)
noise <- matrix(rnorm(length(adjusted)), nrow(adjusted))
soft <- fit_indices(centred) |>
  mutate(signed_r2_noise = fit_indices(centre(noise, targets$group))$signed_r2)
reached <- soft$power[soft$signed_r2 >= RSQ_CUT]
power <- if (length(reached) > 0) min(reached) else FAQ_POWER
soft <- mutate(soft, chosen = power == !!power)

colours <- build(centred, power)
modules <- setdiff(names(sort(table(colours), decreasing = TRUE)), "grey")
members <- \(cl) split(names(cl), cl)[setdiff(unique(cl), "grey")]

# Eigengenes on the uncentred adjusted matrix (tested in 01_Fit) and on the matrix before sv1 was
# removed (a check only); kME on the centred matrix that defined the modules.
eigengenes_of <- function(x) {
  me <- moduleEigengenes(x, colours, excludeGrey = TRUE)$eigengenes
  rownames(me) <- targets$sample_id
  as.matrix(rename_with(me, \(n) str_remove(n, "^ME")))[, modules]
}
eigengenes <- eigengenes_of(t(adjusted))
eigengenes_before <- eigengenes_of(t(E))
centred_eigengenes <- moduleEigengenes(centred, colours, excludeGrey = TRUE)$eigengenes
kme <- as.matrix(signedKME(centred, centred_eigengenes,
  corFnc = "bicor", corOptions = BICOR_TEXT
))
colnames(kme) <- str_remove(colnames(kme), "^kME")

genes <- quant$proteins$genes[rownames(E), ]
observed <- quant$proteins$other$n.observations[rownames(E), targets$sample_id] > 0
membership <- tibble(
  protein = rownames(E), gene = first_symbol(genes$Genes), module = unname(colours),
  is_mito = genes$is_mito, inferred_share = 1 - rowMeans(observed)
) |>
  mutate(kME = kme[cbind(match(protein, rownames(kme)), match(module, colnames(kme)))])

# Module content: fgsea::fora of each module's genes against every detected gene, on the tested
# Hallmark, Reactome (disease branch already out), GO:BP and MitoCarta sets.
content_sets <- c(gs$tested$full[c("Hallmark", "Reactome", "GO:BP")], gs$tested$mito)
set_collection <- collection_of(content_sets)
universe <- setdiff(unique(membership$gene), c("", NA))
content <- map(set_names(modules), \(m) {
  g <- setdiff(unique(membership$gene[membership$module == m]), c("", NA))
  fgsea::fora(unlist(unname(content_sets), recursive = FALSE), g, universe,
    minSize = LABEL_MIN_SIZE, maxSize = TEST_WINDOW$full[2]
  ) |>
    as_tibble() |>
    transmute(
      term = pathway, collection = unname(set_collection[pathway]), overlap, size, p = pval,
      fdr = padj
    )
}) |>
  list_rbind(names_to = "module")

# Each eigengene against sv1 (before removal and after), log2 run depth, the MitoCarta share and
# the contractile score: Pearson r with both sides centred on their group means, so a group
# difference cannot make or hide one. df: n - 4 group means - 1 slope, and one more for the
# sv1-adjusted eigengenes.
nuisance <- list(
  sv1_before = list(x = sv1, me = eigengenes_before), sv1 = list(x = sv1, me = eigengenes),
  run_depth = list(x = d$surrogate$run_depth_log2, me = eigengenes),
  mito_share = list(x = quant$pct_mito[targets$sample_id], me = eigengenes),
  contractile = list(
    x = composition_score(quant, gs$composition$go_muscle_fiber)$score, me = eigengenes
  )
)
guards <- imap(nuisance, \(v, k) {
  r <- cor(centre(t(v$me), targets$group), within_group(v$x, targets$group))[, 1]
  df <- nrow(v$me) - n_distinct(targets$group) - 1 - (k != "sv1_before")
  tibble(module = names(r), nuisance = k, r = r, p = partial_r_p(r, df))
}) |>
  list_rbind()

full_members <- members(colours)[modules]
set.seed(SEED)
draws <- map(seq_len(N_DRAWS), \(i) {
  unlist(map(split(seq_along(targets$group), targets$group), \(idx) sample(idx, PER_GROUP)))
})
stability_draws <- parallel::mclapply(seq_along(draws), \(i) {
  keep <- draws[[i]]
  drawn <- members(build(centre(adjusted[, keep], targets$group[keep]), power))
  tibble(
    draw = i, module = modules,
    jaccard = apply(cbind(jaccard(full_members, drawn), 0), 1, max)
  )
}, mc.cores = max(1, parallel::detectCores() - 2)) |>
  list_rbind()
stability <- stability_draws |>
  summarise(
    median_jaccard = median(jaccard), q25 = quantile(jaccard, 0.25),
    q75 = quantile(jaccard, 0.75), reform_share = mean(jaccard >= REFORM), .by = module
  )

summary <- membership |>
  filter(module != "grey") |>
  summarise(
    size = n(), mito_share = mean(is_mito), inferred_share = mean(inferred_share),
    median_kME = median(kME), .by = module
  ) |>
  left_join(stability, by = "module") |>
  left_join(
    content |>
      slice_min(p, n = 1, by = module, with_ties = FALSE) |>
      select(module, top_set = term, top_collection = collection, top_p = p, top_fdr = fdr),
    by = "module"
  ) |>
  left_join(
    pivot_wider(select(guards, module, nuisance, r),
      names_from = nuisance, values_from = r, names_prefix = "r_"
    ),
    by = "module"
  ) |>
  arrange(match(module, modules))

plot_index <- preview_pdf(file.path(out$reports, "06_modules.pdf"), list(
  "soft threshold: signed scale-free fit, centred data and noise" = \() {
    plot(soft$power, soft$signed_r2,
      type = "b", pch = 16, ylim = range(soft$signed_r2, soft$signed_r2_noise),
      xlab = "Soft-threshold power", ylab = "Signed scale-free R²"
    )
    lines(soft$power, soft$signed_r2_noise, type = "b", pch = 1, col = "grey50")
    abline(h = RSQ_CUT, v = power, lty = 2)
  },
  "module eigengene network" = \() {
    plotEigengeneNetworks(orderMEs(as.data.frame(eigengenes)), "",
      marDendro = c(0, 4, 1, 2), marHeatmap = c(3, 4, 1, 2), xLabelsAngle = 90
    )
  }
))

saveRDS(
  list(
    settings = list(
      power = power, rsq_cut = RSQ_CUT, faq_power = FAQ_POWER, min_size = MIN_SIZE,
      merge = MERGE, n_draws = N_DRAWS, per_group = PER_GROUP, reform = REFORM,
      wgcna = as.character(packageVersion("WGCNA"))
    ),
    soft = soft, colours = colours, modules = modules, membership = membership,
    eigengenes = eigengenes, eigengenes_before = eigengenes_before, content = content,
    guards = guards, stability = stability, stability_draws = stability_draws, summary = summary
  ),
  file.path(out$data, "modules.rds")
)
write_workbook(
  list(
    summary = summary, membership = membership, soft_threshold = soft, content = content,
    guards = guards, stability_draws = stability_draws,
    eigengenes = as_tibble(eigengenes, rownames = "sample_id"), plot_index = plot_index
  ),
  c(
    paste(
      "Per module: proteins (size), MitoCarta and inferred-value shares, median kME, stability",
      "(best-match Jaccard quartiles, share of draws re-formed), top set, r with each check."
    ),
    "Every protein: module (grey = none), MitoCarta, share of values limpa inferred, kME.",
    "Signed scale-free fit and mean connectivity per power, on the centred data and on noise.",
    "fgsea::fora of each module against every detected gene: overlap, size, p, BH FDR.",
    paste(
      "Each eigengene against sv1 (before and after removal), run depth, MitoCarta share and",
      "contractile score, within group: r, p."
    ),
    str_glue("Best-match Jaccard of each module in each of the {N_DRAWS} subsample rebuilds."),
    "Module eigengenes by mouse, sv1 removed.",
    "Which PDF page shows what."
  ),
  out$workbook
)

tibble(power = power, modules = length(modules), grey = sum(colours == "grey"))
select(summary, module, size, mito_share, median_jaccard, reform_share, top_set)
