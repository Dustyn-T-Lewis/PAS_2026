# Every pathway test the figures read, run once: fgsea on each comparison contrast's moderated t
# and on each protein-phenotype association t, and the side lists. fgsea permutes genes, so the
# singscore tests from 01_Fit are the mouse-level check on it. Each shown set's leading edge is
# then checked against the pellet's contractile content.

source(here::here("00_Setup", "Shared_functions", "helpers.R"))

out <- stage_paths("02_Statistics", "03_Enrichment")
inputs <- c(
  gene_sets = output_path("01_Processing", "04_Gene_Sets", "gene_sets.rds"),
  fit = output_path("02_Statistics", "01_Fit", "fit.rds"),
  composition = output_path("02_Statistics", "02_Composition", "composition.rds")
)
gs <- readRDS(inputs[["gene_sets"]])
fit <- readRDS(inputs[["fit"]])
pellet <- readRDS(inputs[["composition"]])$pellet

sets <- map(gs$tested, \(x) unlist(unname(x), recursive = FALSE))
da <- map(set_names(names(gs$tested)), \(u) {
  protein_da(filter(fit$protein_contrasts, universe == u))
})

flatten <- \(x) map_chr(x, \(g) paste(g, collapse = ";"))

ranks <- map(set_names(COMPARISON_CONTRASTS), \(cn) {
  map(da, \(x) gene_ranks(x[x$contrast == cn, ]))
})
# A set's tested members: its genes in the ranking, the same genes in every contrast and
# association.
tested_members <- imap(sets, \(by_set, u) map(by_set, intersect, names(ranks[[1]][[u]])))
# The sets each test shows (the rows sharing `by` are one test): those at FDR <= ALPHA, grouped by
# leading-edge overlap and picked by representative_sets(); the rest, no group and not shown.
mark_shown <- function(tests, by) {
  key <- union(by, c("universe", "term"))
  called <- tests |>
    filter(padj <= ALPHA) |>
    mutate(
      representative_sets(map2(universe, term, \(u, s) tested_members[[u]][[s]]), p, leading_edge),
      .by = all_of(by)
    )
  tests |>
    left_join(select(called, all_of(key), overlap_group, shown), by = key) |>
    mutate(shown = coalesce(shown, FALSE))
}
enrichment_tables <- map(set_names(COMPARISON_CONTRASTS), \(cn) {
  imap(gs$tested, \(collection, u) {
    fgsea_of(da[[u]][da[[u]]$contrast == cn, ], collection, TEST_WINDOW[[u]])
  })
})

families <- gs$goslim |>
  transmute(term, family = str_split(slim, "; ")) |>
  unnest(family) |>
  filter(family != "")
score_stats <- fit$score_contrasts |>
  filter(level == "pathway", contrast %in% COMPARISON_CONTRASTS) |>
  select(
    contrast,
    term = feature, score_logFC = logFC, score_p = P.Value, score_fdr = adj.P.Val, r_group
  )
results <- map(enrichment_tables, \(by_universe) {
  imap(by_universe, \(e, u) mutate(e, universe = u, .before = 1)) |>
    list_rbind()
}) |>
  list_rbind() |>
  mark_shown(c("contrast", "universe")) |>
  left_join(
    summarise(families, families = paste(family, collapse = "; "), .by = term),
    by = "term"
  ) |>
  left_join(score_stats, by = c("contrast", "term")) |>
  transmute(
    contrast, universe,
    collection = database, term, NES, p, padj, size, direction,
    overlap_group, shown, score_logFC, score_p, score_fdr, r_group, families,
    leading_edge = flatten(leading_edge)
  ) |>
  arrange(factor(contrast, COMPARISON_CONTRASTS), universe, collection, p)

# The side lists run on the ranking the main tests used, with side_list_size()'s windows on the
# full proteome's ranked genes.
side_windows <- side_list_size(length(ranks[[1]]$full))
side_list <- function(collection, size) {
  side_sets <- unlist(unname(collection), recursive = FALSE)
  map(COMPARISON_CONTRASTS, \(cn) {
    mutate(fgsea_ranked(side_sets, ranks[[cn]]$full, size), contrast = cn)
  }) |>
    list_rbind() |>
    transmute(
      contrast,
      set = pathway, NES, p = pval, padj, size, direction = if_else(NES > 0, "up", "down"),
      leading_edge = flatten(leadingEdge)
    )
}
compartments <- side_list(gs$compartments, side_windows$compartments)
literature <- side_list(list(Literature = gs$literature_sets), side_windows$literature) |>
  rename(list_fdr = padj) |>
  left_join(gs$literature, by = "set") |>
  relocate(hypothesis, expected, .after = contrast)

# Pathway associations: fgsea on each protein's association t with one phenotype within one sex
# (genes permuted, so its FDR runs optimistic), beside the same set's singscore association,
# which is tested across mice. Each phenotype's shown sets are picked over both universes
# together.
association_tests <- expand_grid(
  sex = names(SEX_CONTRASTS), phenotype = PHENOTYPES, u = names(gs$tested)
)
association_fgsea <- association_tests |>
  pmap(\(sex, phenotype, u) {
    fit$protein_associations |>
      filter(sex == !!sex, phenotype == !!phenotype, universe == u) |>
      transmute(
        feature, gene,
        contrast = phenotype, logFC = estimate, t, P.Value, adj.P.Val, AveExpr
      ) |>
      protein_da() |>
      fgsea_of(gs$tested[[u]], TEST_WINDOW[[u]]) |>
      mutate(sex = sex, universe = u, .before = 1)
  }) |>
  list_rbind() |>
  mark_shown(c("sex", "contrast")) |>
  transmute(
    sex, universe,
    collection = database, phenotype = contrast, term, NES, fgsea_p = p,
    fgsea_fdr = padj, size, overlap_group, shown, leading_edge = flatten(leading_edge)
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

# Does a shown set's leading edge follow the pellet's contractile content rather than the tissue?
# Each protein is z-scored across the 20 mice, so no high-variance protein sets the mean; each
# shown set's leading edge, as the proteins fgsea ranked at the contrast or trait that showed it,
# is averaged per mouse; then Pearson r with the GO:CC contractile muscle fibre score, both sides
# with the four group means removed, so PAS's shift in fibre content and in the proteins does not
# count. The same r is kept for every protein, for the heatmaps' protein strip.
ranked_protein <- map(da, \(x) {
  x <- x[x$contrast == COMPARISON_CONTRASTS[[1]], ]
  keep <- one_per_gene(x$protein, x$gene, x$abundance)
  set_names(x$protein[keep], x$gene[keep])
})
targets <- fit$targets
stopifnot(identical(pellet$sample_id, targets$sample_id))
fibre <- within_group(pellet$go_muscle_fiber, targets$group)
partial_df <- nrow(targets) - n_distinct(targets$group) - 1
z_scored <- map(fit$E_norm, \(E) t(scale(t(E[, targets$sample_id]))))
fibre_cor <- \(x) cor(t(within_group(x, targets$group)), fibre)[, 1]
protein_fibre_r <- imap(z_scored, \(z, u) {
  tibble(
    universe = u, feature = rownames(z),
    gene = fit$protein_contrasts$gene[match(feature, fit$protein_contrasts$feature)],
    r = fibre_cor(z)
  )
}) |>
  list_rbind() |>
  mutate(p = partial_r_p(r, partial_df))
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
stopifnot(!anyNA(fibre_r$r), !anyNA(protein_fibre_r$r))

# fgsea's own table of running scores for the five strongest full-proteome sets each way.
plot_index <- preview_pdf(
  file.path(out$reports, "03_enrichment.pdf"),
  set_names(
    map(COMPARISON_CONTRASTS, \(cn) {
      top <- results |>
        filter(contrast == cn, universe == "full") |>
        slice_min(p, n = 5, by = direction, with_ties = FALSE) |>
        arrange(desc(NES))
      short <- set_label(top$term, 36)
      \() {
        print(fgsea::plotGseaTable(
          set_names(sets$full[top$term], short), ranks[[cn]]$full,
          transmute(top, pathway = short, NES, pval = p, padj),
          gseaParam = 1
        ))
      }
    }),
    paste("strongest sets,", CONTRAST_LABELS[COMPARISON_CONTRASTS])
  )
)

saveRDS(
  list(
    results = results, ranks = ranks, sets = sets, compartments = compartments,
    literature = literature, association_fgsea = association_fgsea, fibre_r = fibre_r,
    protein_fibre_r = protein_fibre_r, fibre_df = partial_df
  ),
  file.path(out$data, "enrichment.rds")
)
write_workbook(
  list(
    fgsea = results, compartments = compartments, literature = literature,
    association_fgsea = association_fgsea, fibre_r = fibre_r,
    protein_fibre_r = protein_fibre_r, plot_index = plot_index
  ),
  c(
    paste(
      "Every tested set and contrast: NES, p, BH FDR, size, leading-edge overlap group and",
      "whether the figures show the set (one per group of overlapping sets at FDR ≤ 0.05),",
      "singscore contrast (log2 FC, p, FDR, r with group), GO Slim families, leading edge."
    ),
    str_glue(
      "GO Slim cellular compartments, fgsea per contrast, full proteome; compartments with more ",
      "than {floor(side_windows$compartments[2])} of the {length(ranks[[1]]$full)} ranked ",
      "genes are not tested."
    ),
    "Literature-informed and ROS sets, fgsea per contrast, full proteome, BH across the list.",
    paste(
      "Every set's fgsea on protein association t per sex and phenotype, with its overlap group",
      "and shown flag (picked as in fgsea, both universes together), beside its singscore",
      "association (slope, r, p, FDR)."
    ),
    str_glue(
      "Every shown set: Pearson r of its leading-edge mean (proteins z-scored across mice) with ",
      "the contractile muscle fibre score, group means removed from both (df {partial_df}), p, ",
      "and the leading edge's protein count."
    ),
    str_glue(
      "Every protein per universe: Pearson r with the contractile muscle fibre score, group ",
      "means removed from both (df {partial_df}), and p."
    ),
    "Which PDF page shows what."
  ),
  out$workbook
)

summarise(results,
  fdr_le_0.05 = sum(padj <= ALPHA), shown = sum(shown), .by = c(contrast, universe)
)
