# Definitions and writers every stage shares, so a contrast, a phenotype or a workbook layout is
# defined once. Every script sources this file; the figure scripts reach it through figures.R.

library(here)
library(dplyr)
library(purrr)
library(tibble)
library(stringr)
library(tidyr)

SEED <- 20260910
ALPHA <- 0.05
# The looser FDR line the protein counts and the sensitivity check also report.
FDR_LOOSE <- 0.10
# DIA-NN precursor and library q-value cutoff, applied in 01_Filtering and again when
# 02_Composition reads the report for haemoglobin.
Q_CUTOFF <- 0.01
# The three questions: PAS against vehicle in females, in males, and the difference between them.
COMPARISON_CONTRASTS <- c(
  female = "PAS_vs_VEH_female", male = "PAS_vs_VEH_male", sex_difference = "treatment_by_sex"
)
SEX_CONTRASTS <- COMPARISON_CONTRASTS[c("female", "male")]
PHENOTYPES <- c(
  "capillary_density", "csa_mean", "satellite_cells_per_fiber",
  "conductance_sol_pyr", "conductance_pla_pyr", "conductance_sol_oct"
)
# The design codes sex F and M; workbooks and the association tables spell it out.
SEX_NAMES <- c(F = "female", M = "male")
# Groups in figure order and their colours, sampled from the design panel, so a group looks the
# same in the step reports and the figures.
FIGURE_GROUPS <- c("VEH_F", "PAS_F", "VEH_M", "PAS_M")
GROUP_COLOURS <- c(VEH_F = "#FDB863", PAS_F = "#D55E00", VEH_M = "#92C5DE", PAS_M = "#0072B2")
SEX_SHAPES <- c(F = 16, M = 17)
# Long contrast names for the workbooks and the step reports.
CONTRAST_LABELS <- c(
  PAS_vs_VEH_female = "PAS vs VEH, female", PAS_vs_VEH_male = "PAS vs VEH, male",
  treatment_by_sex = "Treatment × sex"
)

input_path <- \(...) here("00_Setup", "Input", ...)
output_path <- \(stage, step, file) here(stage, step, "c_data", file)

stage_paths <- function(stage, step, reports = TRUE) {
  root <- here(stage, step)
  dirs <- file.path(root, c("c_data", if (reports) "b_reports"))
  walk(dirs, dir.create, recursive = TRUE, showWarnings = FALSE)
  list(
    data = file.path(root, "c_data"), reports = file.path(root, "b_reports"),
    workbook = file.path(root, "c_data", paste0(tolower(step), ".xlsx")),
    report = file.path(root, "b_reports", paste0(tolower(step), ".pdf"))
  )
}
# A stage's diagnostic plots go to one PDF, b_reports/<step>.pdf; close it with dev.off().
open_report <- \(out, width = 7, height = 5) {
  grDevices::cairo_pdf(out$report, width = width, height = height, onefile = TRUE)
}

# Sets that repeat one another, folded: sets come strongest first, and a set sharing at least
# `shared` of the smaller set's members with a set already kept joins the first such set. Returns
# the kept set each set belongs to, named by set.
fold_overlapping <- function(sets, shared = 0.5) {
  kept <- character()
  into <- set_names(names(sets))
  for (set in names(sets)) {
    overlap <- map_dbl(sets[kept], \(k) {
      length(intersect(k, sets[[set]])) / min(length(k), length(sets[[set]]))
    })
    if (any(overlap >= shared)) into[[set]] <- kept[[which(overlap >= shared)[1]]]
    if (into[[set]] == set) kept <- c(kept, set)
  }
  into
}

# Links (from, to) with both ends among genes, and that count against draws of as many genes from
# the universe matched on degree: each gene is replaced by one from its own tenth of the
# universe's link counts, so a set of well-connected proteins cannot look connected for that
# reason alone. p is the share of draws with at least as many links. Seed before calling.
links_among <- \(links, genes) sum(links$from %in% genes & links$to %in% genes)
degree_matched_links <- function(genes, universe, links, draws, bins = 10) {
  degree <- table(factor(c(links$from, links$to), levels = universe))
  bin <- set_names(dplyr::ntile(as.numeric(degree), bins), universe)
  pools <- split(universe, bin)
  need <- table(bin[genes])
  observed <- links_among(links, genes)
  null <- replicate(draws, {
    links_among(links, unlist(imap(need, \(n, b) pools[[b]][sample.int(length(pools[[b]]), n)])))
  })
  tibble(
    proteins = length(genes), links = observed, expected = mean(null),
    p = (sum(null >= observed) + 1) / (draws + 1)
  )
}

# A set is tested when this many of its genes are detected in the universe (fgsea's minSize and
# maxSize); 04_Gene_Sets trims the lists to it and 03_Enrichment passes it to fgsea.
TEST_WINDOW <- list(full = c(15, 500), mito = c(10, 500))
# Side-list windows on the same count, so sets above 500 stay in; a compartment holding more than
# half the ranked genes is skipped, since the test then mostly reads the rest of the proteome.
# 03_Enrichment tests with these windows and 04_Gene_Sets marks those sets tested.
side_list_size <- function(n_ranked) {
  list(compartments = c(15, n_ranked / 2), literature = c(5, Inf))
}

# Jaccard index (shared / union) between every set of a and every set of b, each a list of members.
jaccard <- function(a, b = a) {
  genes <- unique(c(unlist(a), unlist(b)))
  incidence <- \(x) {
    matrix(vapply(x, \(m) genes %in% m, logical(length(genes))), length(genes),
      dimnames = list(NULL, names(x))
    )
  }
  ia <- incidence(a)
  ib <- incidence(b)
  shared <- crossprod(ia, ib)
  shared / (outer(colSums(ia), colSums(ib), `+`) - shared)
}

# The ranking fgsea tests, from a protein table (feature, gene, t, AveExpr): each protein's t, one
# protein per gene by abundance, named by DIA-NN's first symbol, the name singscore and the
# heatmaps use.
gene_ranks <- function(x) {
  keep <- one_per_gene(x$feature, x$gene, x$AveExpr)
  set_names(x$t[keep], x$gene[keep])
}

# At fgsea's default nPermSimple of 1000 a set with strongly one-sided gene statistics can come
# back without a p-value and drop out of the BH correction unnoticed (fgsea issue 124); fgsea's own
# advice is 10000. Every pathway test runs through fgsea_ranked(), seeded on every call so a
# test's result does not depend on which others ran beside it, and stops if a set in the size
# window comes back without a p-value. Tie warnings are muffled, as enrichVolcano muffles them.
fgsea_ranked <- function(sets, ranks, size) {
  set.seed(SEED)
  res <- withCallingHandlers(
    fgsea::fgsea(sets, ranks,
      minSize = size[1], maxSize = size[2], nPermSimple = 10000
    ),
    warning = \(w) {
      if (str_detect(conditionMessage(w), "ties in the preranked")) invokeRestart("muffleWarning")
    }
  )
  in_window <- map_int(sets, \(s) sum(unique(s) %in% names(ranks)))
  in_window <- names(sets)[in_window >= size[1] & in_window <= size[2]]
  missing <- setdiff(in_window, res$pathway[!is.na(res$pval) & !is.na(res$NES)])
  if (length(missing) > 0) {
    stop("fgsea returned no p-value for ", length(missing), " set(s): ", toString(missing))
  }
  as_tibble(res)
}
# fgsea on one ranking for each collection of a named list, BH within collection. shown marks the
# sets the figures show: of those at FDR <= ALPHA, the ones fgsea::collapsePathways() keeps
# (Korotkevich et al. 2021), taken in order of p. A set is dropped when a more significant set
# explains it: it is no longer enriched (p > ALPHA) among that set's genes, or among the genes
# outside it. The collections are collapsed together, so one set can stand for its near-copies in
# another database. Seeded, since the conditional tests permute. collapse = FALSE skips the step
# for lists whose shown sets nobody reads.
fgsea_of <- function(ranks, collections, size, collapse = TRUE) {
  tests <- imap(collections, \(sets, database) {
    mutate(fgsea_ranked(sets, ranks, size), database = database)
  }) |>
    list_rbind()
  called <- arrange(filter(tests, padj <= ALPHA), pval)
  set.seed(SEED)
  main <- if (collapse && nrow(called) > 1) {
    fgsea::collapsePathways(
      data.table::as.data.table(called), unlist(unname(collections), recursive = FALSE), ranks,
      pval.threshold = ALPHA
    )$mainPathways
  } else {
    called$pathway
  }
  transmute(tests,
    database,
    term = pathway, NES, p = pval, padj, size,
    direction = if_else(NES > 0, "up", "down"), leading_edge = leadingEdge,
    shown = pathway %in% main
  )
}

# One contrast of a protein fit: limpa dpcDE with sample weights, then limma eBayes, the contrast
# refitted as the first coefficient of an equivalent design (limma::contrastAsCoef). contrasts.fit()
# takes the correlation between coefficients as common to all proteins, which is exact only for an
# orthogonal design or equal weights (limma's help page); limpa's weights differ by protein and sv1
# makes the design non-orthogonal, so this keeps the contrast's standard error exact.
fit_contrast <- function(y, design, contrast, weights = TRUE) {
  reparametrised <- limma::contrastAsCoef(design, contrast)$design
  limma::eBayes(limpa::dpcDE(y, reparametrised, sample.weights = weights, plot = FALSE))
}

# One universe's proteins as an EList, its values the universe's normalised log2 abundance.
protein_elist <- function(quant, universe) {
  y <- quant$proteins[quant$universes[[universe]], ]
  y$E <- quant$E_norm[[universe]]
  y
}

# Values with their group mean removed: a vector, or each row of a matrix.
within_group <- \(x, group) x - if (is.matrix(x)) t(apply(x, 1, ave, group)) else ave(x, group)
# Two-sided p of a Pearson r with df residual degrees of freedom; a partial r after removing the
# group means and fitting one slope has n - groups - 1.
partial_r_p <- \(r, df) 2 * stats::pt(-abs(r * sqrt(df / (1 - r^2))), df)

# Each set's collection, from a named list of collections (named lists of sets).
collection_of <- \(collections) {
  set_names(rep(names(collections), lengths(collections)), unlist(map(unname(collections), names)))
}

MIN_MICE_DETECTED <- 15
# A protein counts as measured in a sex when detected in this many of its ten pellets.
MIN_PELLETS <- 3
# A composition score per mouse: over the set's proteins detected in at least MIN_MICE_DETECTED
# mice, the mean of each protein's log2 abundance centred and scaled across mice. Returns the
# proteins scored and the score, in targets order.
composition_score <- function(quant, symbols) {
  targets <- quant$proteins$targets
  E <- quant$E_norm$full[, targets$sample_id]
  detected <- quant$proteins$other$n.observations[rownames(E), targets$sample_id] > 0
  genes <- first_symbol(quant$proteins$genes[rownames(E), "Genes"])
  proteins <- rownames(E)[rowSums(detected) >= MIN_MICE_DETECTED & genes %in% symbols]
  list(proteins = proteins, score = colMeans(t(scale(t(E[proteins, , drop = FALSE])))))
}

# dpcQuant takes about two and a half minutes per detection slope, so each fit is kept in dir;
# delete the file to refit.
dpcquant_cached <- function(y, slope, dir) {
  file <- file.path(dir, sprintf("dpcquant_slope_%s.rds", slope))
  if (!file.exists(file)) {
    saveRDS(limpa::dpcQuant(y, "Protein.Group", dpc.slope = slope, verbose = FALSE), file)
  }
  readRDS(file)
}

# Values with the surrogate variable removed and the group means kept, for the views that are not
# models (06_Modules, 04_PCA).
sv1_removed <- function(E, sv1, group) {
  limma::removeBatchEffect(E, covariates = sv1, design = model.matrix(~ 0 + group))
}

# Median centring is written out: limma's "scale" divides by column medians, which suits unlogged
# intensities, not log2 values.
normalize <- function(E, method) {
  switch(method,
    none = E,
    median = {
      medians <- apply(E, 2, median)
      sweep(E, 2, medians) + mean(medians)
    },
    limma::normalizeBetweenArrays(E, method)
  )
}

# Run depth, the covariate the surrogate variable tracks: log2 precursors identified in each run.
run_depth_log2 <- function(run_qc, sample_id) {
  log2(run_qc$precursors[match(sample_id, run_qc$sample_id)])
}

# DIA-NN lists every gene of a protein group; the first names the group.
first_symbol <- \(genes) str_split_i(genes, ";", 1)

# A list column as text, each row's members joined by ";", as every workbook writes gene lists.
collapse_members <- \(x) map_chr(x, \(m) paste(m, collapse = ";"))

# Π (Xiao et al. 2014): p raised to |log2 fold change|. A ranking that rewards large changes;
# it controls no error rate, and Π <= 0.05 can include proteins with p > 0.05.
pi_score <- \(p, logfc) p^abs(logfc)

tier_counts <- function(p, fdr) {
  tibble(
    tests = length(p), p_le_0.05 = sum(p <= ALPHA), fdr_le_0.10 = sum(fdr <= FDR_LOOSE),
    fdr_le_0.05 = sum(fdr <= ALPHA)
  )
}

# Smallest set fgsea::fora tests when naming a STRING cluster or reading a module's content.
LABEL_MIN_SIZE <- 10

# One protein per gene: the most abundant protein represents the gene, ties broken by accession.
# Returns a logical keep vector in input order.
one_per_gene <- function(protein, gene, abundance) {
  o <- order(gene, -abundance, protein)
  keep <- logical(length(protein))
  keep[o] <- !duplicated(gene[o])
  keep & !is.na(gene) & gene != ""
}

# Workbooks name a column the same way whichever package computed it: p and its BH FDR fdr, logFC,
# NES, set, protein, abundance and pi_score. The rds files keep the packages' names, which the
# figures read; house_names() renames the ones that differ as a workbook is written, so a table
# whose feature is not a protein names it set first.
house_names <- \(x) {
  rename(x, any_of(c(
    p = "P.Value", fdr = "adj.P.Val", fdr = "padj", abundance = "AveExpr", set = "term",
    p = "fgsea_p", fdr = "fgsea_fdr", fdr = "list_fdr", pi_score = "pi", protein = "feature"
  )))
}

# Every workbook opens on read_me, which says what each sheet holds.
write_workbook <- function(sheets, holds, file) {
  sheets <- map(sheets, house_names)
  read_me <- tibble(sheet = names(sheets), holds = holds)
  writexl::write_xlsx(c(list(read_me = read_me), sheets), file)
}
