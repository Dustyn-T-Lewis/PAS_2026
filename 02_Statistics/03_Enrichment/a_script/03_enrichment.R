# Runs every pathway test the figures read, once: fgsea on each contrast's moderated t, on each
# protein-phenotype association t, and on the side lists. fgsea permutes genes; the singscore
# tests from 01_Fit sit beside it as the test across mice. Shown sets that repeat a stronger set's
# leading edge are folded into it, and each shown set's leading edge is correlated with the
# pellet's contractile content.
# Inputs: gene_sets.rds and proteins.rds from 01_Processing; fit.rds and composition.rds.
# Outputs: c_data/enrichment.rds, the workbook and the report.

source(here::here("00_Setup", "Shared_functions", "helpers.R"))

out <- stage_paths("02_Statistics", "03_Enrichment")
gene_sets <- readRDS(output_path("01_Processing", "04_Gene_Sets", "gene_sets.rds"))
quant <- readRDS(output_path("01_Processing", "02_Quantification", "proteins.rds"))
fit <- readRDS(output_path("02_Statistics", "01_Fit", "fit.rds"))
pellet <- readRDS(output_path("02_Statistics", "02_Composition", "composition.rds"))$pellet

sets <- map(gene_sets$tested, \(x) unlist(unname(x), recursive = FALSE))
universes <- set_names(names(gene_sets$tested))

ranks <- map(set_names(COMPARISON_CONTRASTS), \(cn) {
  map(universes, \(u) gene_ranks(filter(fit$protein_contrasts, universe == u, contrast == cn)))
})
enrichment_tables <- map(set_names(COMPARISON_CONTRASTS), \(cn) {
  imap(gene_sets$tested, \(collection, u) {
    mutate(fgsea_of(ranks[[cn]][[u]], collection, TEST_WINDOW[[u]]), contrast = cn, .before = 1)
  })
})

score_stats <- fit$score_contrasts |>
  filter(level == "pathway", contrast %in% COMPARISON_CONTRASTS) |>
  select(
    contrast,
    term = feature, score_logFC = logFC, score_p = P.Value, score_fdr = adj.P.Val
  )
results <- map(enrichment_tables, \(by_universe) {
  imap(by_universe, \(e, u) mutate(e, universe = u, .before = 1)) |>
    list_rbind()
}) |>
  list_rbind() |>
  left_join(score_stats, by = c("contrast", "term")) |>
  transmute(
    contrast, universe,
    collection = database, term, NES, p, padj, size, direction,
    shown, score_logFC, score_p, score_fdr,
    leading_edge = collapse_members(leading_edge)
  ) |>
  arrange(factor(contrast, COMPARISON_CONTRASTS), universe, collection, p)
open_report(out)
# fgsea's own table of running scores for the five strongest full-proteome sets each way.
walk(COMPARISON_CONTRASTS, \(cn) {
  top <- results |>
    filter(contrast == cn, universe == "full") |>
    slice_min(p, n = 5, by = direction, with_ties = FALSE) |>
    arrange(desc(NES))
  short <- str_remove(top$term, "^[A-Z]+_") |>
    str_replace_all("_", " ") |>
    str_to_sentence() |>
    str_trunc(36)
  print(fgsea::plotGseaTable(
    set_names(sets$full[top$term], short), ranks[[cn]]$full,
    transmute(top, pathway = short, NES, pval = p, padj),
    gseaParam = 1
  ))
})

# The side lists run on the ranking the main tests used. Sets above 500 stay in, but a compartment
# holding more than half the ranked genes is skipped, since its test then mostly reads the rest of
# the proteome.
side_windows <- list(
  compartments = c(SIDE_LIST_MIN[["compartments"]], length(ranks[[1]]$full) / 2),
  literature = c(SIDE_LIST_MIN[["literature"]], Inf)
)
side_list <- function(collection, size) {
  map(COMPARISON_CONTRASTS, \(cn) {
    mutate(fgsea_of(ranks[[cn]]$full, collection, size, collapse = FALSE), contrast = cn)
  }) |>
    list_rbind() |>
    transmute(
      contrast,
      set = term, NES, p, padj, size, direction, leading_edge = collapse_members(leading_edge)
    )
}
compartments <- side_list(gene_sets$compartments, side_windows$compartments)
literature <- side_list(list(Literature = gene_sets$literature_sets), side_windows$literature) |>
  rename(list_fdr = padj) |>
  left_join(gene_sets$literature, by = "set") |>
  relocate(hypothesis, expected, .after = contrast)

# Pathway associations: fgsea on each protein's association t with one phenotype within one sex
# (genes permuted, so its FDR runs optimistic), beside the same set's singscore association,
# which is tested across mice.
association_tests <- expand_grid(
  sex = names(SEX_CONTRASTS), phenotype = PHENOTYPES, u = names(gene_sets$tested)
)
association_fgsea <- association_tests |>
  pmap(\(sex, phenotype, u) {
    fit$protein_associations |>
      filter(sex == !!sex, phenotype == !!phenotype, universe == u) |>
      gene_ranks() |>
      fgsea_of(gene_sets$tested[[u]], TEST_WINDOW[[u]]) |>
      mutate(sex = sex, universe = u, contrast = phenotype, .before = 1)
  }) |>
  list_rbind() |>
  transmute(
    sex, universe,
    collection = database, phenotype = contrast, term, NES, fgsea_p = p,
    fgsea_fdr = padj, size, shown, leading_edge = collapse_members(leading_edge)
  ) |>
  left_join(
    fit$score_associations |>
      filter(level == "pathway") |>
      select(sex, phenotype,
        term = feature, score_slope = estimate, score_r = r,
        score_r_veh = r_veh, score_r_pas = r_pas, score_p = P.Value, score_fdr = adj.P.Val
      ),
    by = c("sex", "phenotype", "term")
  ) |>
  arrange(sex, phenotype, collection, fgsea_p)

# Figure 1 lists a shown set once per test and direction: taken strongest first (FDR, then p), a set
# whose leading edge shares two thirds of the smaller of the two leading edges with a stronger set
# (fold_overlapping()) is folded into it, so two databases' names for the same proteins take one
# row. Trait rows pool both sexes.
LEADING_EDGE_SHARED <- 2 / 3
fold <- function(x, ...) {
  x |>
    filter(shown) |>
    arrange(padj, p) |>
    distinct(pick(..., term), .keep_all = TRUE) |>
    mutate(
      folded_into = unname(fold_overlapping(
        set_names(str_split(leading_edge, ";"), term), LEADING_EDGE_SHARED
      )),
      .by = c(...)
    ) |>
    select(..., term, folded_into)
}
results <- left_join(results,
  fold(results, contrast, universe, direction),
  by = c("contrast", "universe", "direction", "term")
)
association_fgsea <- mutate(association_fgsea, direction = if_else(NES > 0, "up", "down"))
association_fgsea <- association_fgsea |>
  left_join(
    fold(rename(association_fgsea, padj = fgsea_fdr, p = fgsea_p), phenotype, universe, direction),
    by = c("phenotype", "universe", "direction", "term")
  )

# The count bars of Figure 1: sets at FDR <= ALPHA per test, direction and database, all of them
# and the distinct ones the figures show.
set_counts <- bind_rows(
  transmute(results, contrast, collection, direction, fdr = padj, shown),
  transmute(association_fgsea, sex, phenotype, collection, direction, fdr = fgsea_fdr, shown)
) |>
  filter(fdr <= ALPHA) |>
  summarise(
    distinct_fdr_le_0.05 = sum(shown), all_fdr_le_0.05 = n(),
    .by = c(contrast, sex, phenotype, direction, collection)
  )

# Checks whether a shown set's leading edge follows the pellet's contractile content. Each protein
# is z-scored across the 20 mice, so no high-variance protein sets the mean; each shown set's
# leading edge, as the proteins fgsea ranked at the contrast or trait that showed it, is averaged
# per mouse; then Pearson r with the GO:CC contractile muscle fibre score, both sides with the four
# group means removed, so PAS's shift in fibre content and in the proteins does not count.
ranked_protein <- map(universes, \(u) {
  x <- filter(fit$protein_contrasts, universe == u, contrast == COMPARISON_CONTRASTS[[1]])
  keep <- one_per_gene(x$feature, x$gene, x$AveExpr)
  set_names(x$feature[keep], x$gene[keep])
})
targets <- quant$proteins$targets
fibre <- within_group(pellet$go_muscle_fiber, targets$group)
partial_df <- nrow(targets) - n_distinct(targets$group) - 1
z_scored <- map(quant$E_norm, \(E) t(scale(t(E))))
fibre_cor <- \(x) cor(t(within_group(x, targets$group)), fibre)[, 1]
fibre_r <- bind_rows(
  results |>
    filter(shown) |>
    transmute(test = "contrast", contrast, universe, term, leading_edge),
  association_fgsea |>
    filter(shown) |>
    transmute(test = "phenotype", sex, phenotype, universe, term, leading_edge)
) |>
  mutate(
    proteins = map2(universe, leading_edge, \(u, g) {
      unname(ranked_protein[[u]][str_split_1(g, ";")])
    }),
    n_leading_edge = lengths(proteins),
    r = map2_dbl(universe, proteins, \(u, p) {
      fibre_cor(matrix(colMeans(z_scored[[u]][p, , drop = FALSE]), 1))
    }),
    p = partial_r_p(r, partial_df)
  ) |>
  select(test, contrast, sex, phenotype, universe, term, n_leading_edge, r, p)

invisible(dev.off())

saveRDS(
  list(
    results = results, compartments = compartments, literature = literature,
    association_fgsea = association_fgsea, set_counts = set_counts, fibre_r = fibre_r
  ),
  file.path(out$data, "enrichment.rds")
)
write_workbook(
  list(
    fgsea = results, compartments = compartments, literature = literature,
    association_fgsea = association_fgsea, set_counts = set_counts, fibre_r = fibre_r
  ),
  c(
    paste(
      "Every tested set and contrast: NES, p, BH FDR, size, whether the figures show the set",
      "(at FDR ≤ 0.05 and kept by fgsea::collapsePathways, so no stronger set explains it),",
      "singscore contrast (log2 FC, p, FDR), leading edge, and the stronger set it folds into."
    ),
    str_glue(
      "GO Slim cellular compartments, fgsea per contrast, full proteome; compartments with more ",
      "than {floor(side_windows$compartments[2])} of the {length(ranks[[1]]$full)} ranked ",
      "genes are not tested."
    ),
    "Literature-informed and ROS sets, fgsea per contrast, full proteome, BH across the list.",
    paste(
      "Every set's fgsea on protein association t per sex and phenotype, with its shown flag",
      "(picked as in the fgsea sheet, within each universe), beside its singscore",
      "association (slope, r, p, FDR), and the stronger set it folds into."
    ),
    "Sets at FDR ≤ 0.05 per test, direction and database: all, and the distinct ones shown.",
    str_glue(
      "Every shown set: Pearson r of its leading-edge mean (proteins z-scored across mice) with ",
      "the contractile muscle fibre score, group means removed from both (df {partial_df}), p, ",
      "and the leading edge's protein count."
    )
  ),
  out$workbook
)
