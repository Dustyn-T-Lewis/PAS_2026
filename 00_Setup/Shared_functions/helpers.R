# Definitions and writers every stage shares, so a contrast, a phenotype or a workbook layout is
# defined once. Every script sources this file; it sources figures.R after the constants.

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
CONTRASTS <- c(
  "PAS_vs_VEH_female", "PAS_vs_VEH_male", "treatment_by_sex", "sex_in_VEH", "sex_in_PAS"
)
# The three questions; the two baseline sex contrasts are context.
COMPARISON_CONTRASTS <- c(
  female = "PAS_vs_VEH_female", male = "PAS_vs_VEH_male", sex_difference = "treatment_by_sex"
)
SEX_CONTRASTS <- COMPARISON_CONTRASTS[c("female", "male")]
COMPARISON_OF_CONTRAST <- c(
  set_names(names(COMPARISON_CONTRASTS), COMPARISON_CONTRASTS),
  sex_in_VEH = "context", sex_in_PAS = "context"
)
PHENOTYPES <- c(
  "capillary_density", "csa_mean", "satellite_cells_per_fiber",
  "conductance_sol_pyr", "conductance_pla_pyr", "conductance_sol_oct"
)
# The design codes sex F and M; workbooks and the association tables spell it out.
SEX_NAMES <- c(F = "female", M = "male")
# figures.R reads these constants, so it is sourced once they exist; tables.R uses figures.R.
source(here::here("00_Setup", "Shared_functions", "figures.R"))
source(here::here("00_Setup", "Shared_functions", "tables.R"))

input_path <- \(...) here("00_Setup", "Input", ...)
output_path <- \(stage, step, file) here(stage, step, "c_data", file)

stage_paths <- function(stage, step, reports = TRUE) {
  root <- here(stage, step)
  dirs <- file.path(root, c("c_data", if (reports) "b_reports"))
  walk(dirs, dir.create, recursive = TRUE, showWarnings = FALSE)
  list(
    data = file.path(root, "c_data"), reports = file.path(root, "b_reports"),
    workbook = file.path(root, "c_data", paste0(tolower(step), ".xlsx"))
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

# Sets called in one test are grouped by the proteins they share, as EnrichmentMap and DAVID group
# them (Merico et al. 2010, PLoS One, doi:10.1371/journal.pone.0013984; Huang et al. 2007, Genome
# Biol, doi:10.1186/gb-2007-8-9-r183), on HRvLR's average-linkage Jaccard tree: cut at 0.70, a
# group's sets share on average at least 30% of their proteins.
OVERLAP_CUT <- 0.70
SPECIFIC_WINDOW <- 10

# One test's sets, each given as its tested genes (sets) and its p: average-linkage clustering
# on 1 - Jaccard (shared / union), cut at `cut`, of the tested genes or, with members =
# "leading_edge", of each set's leading edge, the genes that carry its enrichment score
# (Subramanian et al. 2005, PNAS, doi:10.1073/pnas.0506580102). Each group shows the smallest set
# (tested genes) with p within `window`-fold of the group's best, ties to the smaller p. Returns
# one row per set: overlap_group and shown.
representative_sets <- function(sets, p, leading_edge = NULL,
                                members = c("tested", "leading_edge"),
                                cut = OVERLAP_CUT, window = SPECIFIC_WINDOW) {
  members <- match.arg(members)
  tree_on <- if (members == "tested") sets else leading_edge
  size <- lengths(sets)
  # hclust needs two sets; a lone set is its own group.
  group <- if (length(p) > 1) {
    cutree(hclust(as.dist(1 - jaccard(tree_on)), "average"), h = cut)
  } else {
    1L
  }
  near_best <- p <= window * ave(p, group, FUN = min)
  pick <- order(group, !near_best, size, p)
  tibble(overlap_group = unname(group), shown = seq_along(p) %in% pick[!duplicated(group[pick])])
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

# A protein table (feature, gene, contrast, logFC, t, P.Value, adj.P.Val, AveExpr) in
# enrichVolcano's form, which ranks by the moderated t, and the ranking fgsea tests: one protein
# per gene by abundance, named by gene.
protein_da <- function(x) {
  x |>
    transmute(
      protein = feature, gene, contrast, logFC, t, P.Value, adj.P.Val, abundance = AveExpr
    ) |>
    enrichVolcano::as_da(species = "Mus musculus")
}
gene_ranks <- function(da) {
  keep <- one_per_gene(da$protein, da$gene, da$abundance) & !is.na(da$rank)
  set_names(da$rank[keep], da$gene[keep])
}

# At fgsea's default nPermSimple of 1000 a set with strongly one-sided gene statistics can come
# back without a p-value and drop out of the BH correction unnoticed (fgsea issue 124); fgsea's own
# advice is 10000. Every pathway test runs through fgsea_ranked(), seeded on every call so a
# test's result does not depend on which others ran beside it, and stops if a set in the size
# window comes back without a p-value. Tie warnings are muffled, as enrichVolcano muffles them.
FGSEA_PERMUTATIONS <- 10000
fgsea_ranked <- function(sets, ranks, size) {
  set.seed(SEED)
  res <- withCallingHandlers(
    fgsea::fgsea(sets, ranks,
      minSize = size[1], maxSize = size[2], nPermSimple = FGSEA_PERMUTATIONS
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
# fgsea on one enrichVolcano table for each collection of a named list, BH within collection.
fgsea_of <- function(da, collections, size) {
  ranks <- gene_ranks(da)
  imap(collections, \(sets, database) {
    fgsea_ranked(sets, ranks, size) |>
      transmute(
        contrast = da$contrast[1], database, term = pathway, NES, p = pval, padj, size,
        direction = if_else(NES > 0, "up", "down"), leading_edge = leadingEdge
      )
  }) |>
    list_rbind()
}

# One universe's proteins as an EList, its values the universe's normalised log2 abundance.
protein_elist <- function(quant, universe) {
  y <- quant$proteins[quant$universes[[universe]], ]
  y$E <- quant$E_norm[[universe]]
  y
}

# Values with their group mean removed: a vector, or each row of a matrix.
within_group <- function(x, group) {
  if (is.matrix(x)) {
    return(x - t(apply(x, 1, \(v) ave(v, group))))
  }
  x - ave(x, group)
}
# Two-sided p of a Pearson r with df residual degrees of freedom; a partial r after removing the
# group means and fitting one slope has n - groups - 1.
partial_r_p <- \(r, df) 2 * pt(-abs(r * sqrt(df / (1 - r^2))), df)

# Each set's collection, from a named list of collections (named lists of sets).
collection_of <- function(collections) {
  imap(collections, \(sets, k) set_names(rep(k, length(sets)), names(sets))) |>
    unname() |>
    unlist()
}

# Pellet composition: MSigDB GO:CC sets (mouse symbols, msigdbr's ortholog map), fetched in
# 04_Gene_Sets. MSigDB 2026.1 carries no myofibril, sarcoplasmic reticulum or collagen-containing
# ECM set, so the nearest set it does carry stands in for each.
COMPOSITION_SETS <- c(
  go_muscle_fiber = "GOCC_CONTRACTILE_MUSCLE_FIBER",
  go_sr_membrane = "GOCC_SARCOPLASMIC_RETICULUM_MEMBRANE",
  go_blood = "GOCC_BLOOD_MICROPARTICLE",
  go_basement = "GOCC_BASEMENT_MEMBRANE",
  go_myelin = "GOCC_MYELIN_SHEATH"
)
MIN_MICE_DETECTED <- 15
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

# dpcQuant takes about two and a half minutes per detection slope, so each fit is kept in c_data/
# and refitted when the filtered precursors change or REFIT_DPCQUANT=TRUE.
dpcquant_cache <- \(dir, slope) file.path(dir, sprintf("dpcquant_slope_%s.rds", slope))
dpcquant_cached <- function(y, slope, file) {
  fingerprint <- c(dim(y), sum(y$E, na.rm = TRUE))
  refit <- isTRUE(as.logical(Sys.getenv("REFIT_DPCQUANT", "FALSE")))
  cached <- if (file.exists(file) && !refit) readRDS(file)
  if (is.null(cached) || !identical(attr(cached, "fingerprint"), fingerprint)) {
    cached <- limpa::dpcQuant(y, "Protein.Group", dpc.slope = slope, verbose = FALSE)
    attr(cached, "fingerprint") <- fingerprint
    saveRDS(cached, file)
  }
  cached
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

# Set names in MSigDB style: upper case, runs of other characters as one underscore.
set_id <- \(x) str_to_upper(str_replace_all(x, "[^A-Za-z0-9]+", "_"))

# STRING v12, mouse, medium confidence. map(), get_clusters() and get_interactions() read the
# copies in 00_Setup/Input/STRING_v12, but STRINGdb$new() contacts string-db.org every time it is
# constructed and get_ppi_enrichment() is computed on that server.
string_db <- function() {
  STRINGdb::STRINGdb$new(
    version = "12.0", species = 10090, score_threshold = 400, network_type = "full",
    input_directory = input_path("STRING_v12")
  )
}

# Π (Xiao et al. 2014): p raised to |log2 fold change|. A ranking that rewards large changes;
# it controls no error rate, and Π <= 0.05 can include proteins with p > 0.05.
pi_score <- \(p, logfc) p^abs(logfc)

tier_counts <- function(p, fdr, pi = NULL) {
  tibble(
    tests = length(p), p_le_0.05 = sum(p <= ALPHA),
    pi_le_0.05 = if (!is.null(pi)) sum(pi <= ALPHA),
    fdr_le_0.10 = sum(fdr <= FDR_LOOSE), fdr_le_0.05 = sum(fdr <= ALPHA)
  )
}

# One protein per gene, the rule enrichVolcano applies: the most abundant protein represents the
# gene, ties broken by accession. Returns a logical keep vector in input order.
one_per_gene <- function(protein, gene, abundance) {
  o <- order(gene, -abundance, protein)
  keep <- logical(length(protein))
  keep[o] <- !duplicated(gene[o])
  keep & !is.na(gene) & gene != ""
}

# Reactome's disease and infection branch, left out of the tested Reactome sets and of labels.
REACTOME_DISEASE <- paste0(
  "INFECTION|INFECTIOUS|DISEASE|VIRUS|VIRAL|CANCER|BACTERIAL|LEISHMANIA|SARS_COV|HIV|",
  "INFLUENZA|DEFECTIVE|MUTANT|VARIANT"
)

# A protein group's name: its most over-represented term (fgsea::fora against the detected
# proteome, BH across the sets tested for that group) when that term reaches FDR <= 0.05, else
# "unannotated". Used for STRING clusters, so no group is named by a chance hit.
LABEL_MIN_SIZE <- 10
label_groups <- function(groups, collections, universe) {
  sets <- unlist(unname(collections), recursive = FALSE)
  sets <- sets[!str_detect(names(sets), paste0("^REACTOME_.*(", REACTOME_DISEASE, ")"))]
  map(groups, \(g) {
    top <- fgsea::fora(sets, g, universe,
      minSize = LABEL_MIN_SIZE, maxSize = TEST_WINDOW$full[2]
    ) |>
      as_tibble() |>
      slice_min(pval, n = 1, with_ties = FALSE)
    named <- nrow(top) == 1 && top$padj <= ALPHA
    tibble(
      size = length(g), label = if (named) top$pathway else "unannotated",
      label_fdr = if (named) top$padj else NA_real_, members = paste(g, collapse = ";")
    )
  }) |>
    list_rbind() |>
    mutate(label_id = str_trunc(
      str_remove(str_to_upper(label), "^(HALLMARK|REACTOME)_"),
      40,
      ellipsis = ""
    ), .after = label)
}

# log2 abundance minus the protein's mean over its own sex's vehicle mice. targets lists the
# columns of values in order.
centre_on_vehicle <- function(values, targets) {
  vehicle_mean <- vapply(c(F = "VEH_F", M = "VEH_M"), \(g) {
    rowMeans(values[, targets$group == g, drop = FALSE])
  }, numeric(nrow(values)))
  values - vehicle_mean[, targets$sex]
}

# A step's preview PDF: one landscape page per named function, each drawing with a package's own
# plot or base graphics; cairo, so Π and ≤ render. Returns the rows of the workbook's plot_index.
preview_pdf <- function(file, pages) {
  cairo_pdf(file, width = 7, height = 5, onefile = TRUE)
  on.exit(dev.off())
  defaults <- par(no.readonly = TRUE)
  walk(pages, \(draw) {
    draw()
    par(defaults)
  })
  tibble(file = basename(file), page = seq_along(pages), shows = names(pages))
}

# fgsea's own table of running scores for the five strongest sets each way among results (term, NES,
# p, padj, direction), on the ranking they were tested against; a preview_pdf page.
gsea_table_page <- function(results, sets, ranks) {
  top <- results |>
    slice_min(p, n = 5, by = direction, with_ties = FALSE) |>
    arrange(desc(NES))
  short <- set_label(top$term, 36)
  print(fgsea::plotGseaTable(
    set_names(sets[top$term], short), ranks,
    transmute(top, pathway = short, NES, pval = p, padj),
    gseaParam = 1
  ))
}

# Workbooks name a column the same way whichever package computed it: p and its BH FDR fdr, logFC,
# NES, set, protein, abundance and pi_score. The rds files keep the packages' names, which the
# figures read; house_names() renames the ones that differ as a workbook is written, so a table
# whose feature is not a protein names it set first.
HOUSE_NAMES <- c(
  p = "P.Value", fdr = "adj.P.Val", fdr = "padj", abundance = "AveExpr", set = "term",
  p = "fgsea_p", fdr = "fgsea_fdr", fdr = "list_fdr", pi_score = "pi", protein = "feature"
)
house_names <- \(x) rename(x, any_of(HOUSE_NAMES))

# Every workbook opens on read_me and ends with the packages loaded, including those called
# through :: without being attached.
write_workbook <- function(sheets, holds, file) {
  stopifnot(length(sheets) == length(holds))
  sheets <- map(sheets, house_names)
  sheets <- c(sheets, list(
    package_versions = sessioninfo::package_info("loaded", dependencies = FALSE) |>
      as_tibble() |>
      dplyr::select(package, version = loadedversion, source)
  ))
  read_me <- tibble(sheet = names(sheets), holds = c(holds, "Packages loaded at run time."))
  writexl::write_xlsx(c(list(read_me = read_me), sheets), file)
}
