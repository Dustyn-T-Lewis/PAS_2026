# The statistical helpers of 00_Setup/Shared_functions/helpers.R, each against a value worked out
# by hand or by a base R function.
#   Rscript -e 'testthat::test_dir("tests/testthat")'
library(testthat)
suppressPackageStartupMessages(source(here::here("00_Setup", "Shared_functions", "helpers.R")))

test_that("jaccard is shared over union", {
  sets <- list(x = c("a", "b"), y = c("b", "c"), z = "d")
  j <- jaccard(sets)
  expect_equal(unname(diag(j)), c(1, 1, 1))
  expect_equal(j["x", "y"], 1 / 3)
  expect_equal(j["x", "z"], 0)
  expect_equal(jaccard(sets["x"], sets["y"])[1, 1], 1 / 3)
})

test_that("one_per_gene keeps the most abundant protein, ties to the first accession", {
  keep <- one_per_gene(
    protein = c("P2", "P1", "P3", "P4", "P5", "P6"),
    gene = c("A", "A", "B", "B", NA, ""),
    abundance = c(5, 5, 1, 2, 9, 9)
  )
  expect_equal(keep, c(FALSE, TRUE, FALSE, TRUE, FALSE, FALSE))
})

test_that("gene_ranks names one t per gene", {
  x <- tibble(
    feature = c("P1", "P2", "P3"), gene = c("A", "A", "B"), t = c(1, 2, -3), AveExpr = c(10, 12, 8)
  )
  expect_equal(gene_ranks(x), c(A = 2, B = -3))
})

test_that("pi_score raises p to the absolute log2 fold change", {
  expect_equal(pi_score(0.01, 2), 1e-4)
  expect_equal(pi_score(0.01, -2), 1e-4)
  expect_equal(pi_score(0.2, 0), 1)
})

test_that("partial_r_p matches cor.test at n - 2 degrees of freedom", {
  x <- c(1.2, 2.9, 3.1, 4.8, 5.2, 6.9, 7.4)
  y <- c(2.0, 1.1, 3.9, 3.2, 6.1, 5.0, 8.3)
  test <- cor.test(x, y)
  expect_equal(partial_r_p(unname(test$estimate), length(x) - 2), test$p.value)
  expect_equal(partial_r_p(-unname(test$estimate), length(x) - 2), test$p.value)
})

test_that("within_group removes each group's mean from a vector and from matrix rows", {
  group <- c("a", "a", "b", "b")
  expect_equal(within_group(c(1, 3, 10, 20), group), c(-1, 1, -5, 5))
  m <- rbind(c(1, 3, 10, 20), c(0, 0, 4, 8))
  expect_equal(within_group(m, group), rbind(c(-1, 1, -5, 5), c(0, 0, -2, 2)))
})

test_that("normalize centres column medians on their mean and passes other methods to limma", {
  E <- cbind(a = c(1, 2, 3), b = c(4, 6, 8), c = c(0, 1, 5))
  expect_identical(normalize(E, "none"), E)
  centred <- normalize(E, "median")
  expect_equal(unname(apply(centred, 2, median)), rep(3, 3))
  expect_equal(centred[, "b"] - centred[, "a"], c(-1, 0, 1))
  expect_equal(normalize(E, "quantile"), limma::normalizeBetweenArrays(E, "quantile"))
})

test_that("representative_sets shows the smallest near-best set of each overlap group", {
  sets <- list(big = letters[1:10], small = letters[1:9], apart = letters[11:20])
  near <- representative_sets(sets, p = c(0.001, 0.002, 0.01))
  expect_equal(near$overlap_group[1], near$overlap_group[2])
  expect_false(near$overlap_group[3] == near$overlap_group[1])
  expect_equal(near$shown, c(FALSE, TRUE, TRUE))
  far <- representative_sets(sets, p = c(0.0001, 0.01, 0.01))
  expect_equal(far$shown, c(TRUE, FALSE, TRUE))
})

test_that("representative_sets groups by leading edge when one is given, and keeps a lone set", {
  sets <- list(x = letters[1:10], y = letters[1:10])
  edges <- list(x = c("a", "b"), y = c("i", "j"))
  expect_equal(representative_sets(sets, c(0.01, 0.02), edges)$shown, c(TRUE, TRUE))
  lone <- representative_sets(sets["x"], 0.03)
  expect_equal(lone$overlap_group, 1L)
  expect_true(lone$shown)
})

test_that("tier_counts counts each threshold, with Π only when given", {
  p <- c(0.001, 0.04, 0.2)
  fdr <- c(0.03, 0.08, 0.3)
  counts <- tier_counts(p, fdr, pi = c(0.0001, 0.2, 0.5))
  expect_equal(
    unlist(counts), c(tests = 3, p_le_0.05 = 2, pi_le_0.05 = 1, fdr_le_0.10 = 2, fdr_le_0.05 = 1)
  )
  expect_false("pi_le_0.05" %in% names(tier_counts(p, fdr)))
})

test_that("collection_of maps each set to its collection", {
  collections <- list(Hallmark = list(h1 = "a", h2 = "b"), KEGG = list(k1 = "c"))
  expect_equal(collection_of(collections), c(h1 = "Hallmark", h2 = "Hallmark", k1 = "KEGG"))
})

test_that("fgsea_ranked is seeded and stops when a set in the window has no p-value", {
  set.seed(1)
  ranks <- set_names(sort(rnorm(200)), paste0("g", 1:200))
  sets <- list(low = paste0("g", 1:20), spread = paste0("g", seq(1, 200, 10)))
  first <- fgsea_ranked(sets, ranks, c(15, 500))
  expect_equal(first, fgsea_ranked(sets, ranks, c(15, 500)))
  expect_lt(first$NES[first$pathway == "low"], 0)
  expect_equal(nrow(fgsea_ranked(sets, ranks, c(25, 500))), 0)
})

test_that("fgsea_of drops a set a stronger set explains and shows an unrelated one", {
  set.seed(1)
  ranks <- set_names(sort(rnorm(400)), paste0("g", 1:400))
  collections <- list(
    first = list(low = paste0("g", 1:30), high = paste0("g", 371:400)),
    # Half of low, spread evenly through it, diluted with five genes from the middle.
    second = list(low_part = paste0("g", c(seq(1, 30, 2), 196:200)))
  )
  res <- fgsea_of(ranks, collections, c(15, 500))
  expect_true(all(res$padj <= ALPHA))
  expect_true(res$shown[res$term == "low"])
  expect_false(res$shown[res$term == "low_part"])
  expect_true(res$shown[res$term == "high"])
  expect_equal(res$direction[res$term == "high"], "up")
  expect_equal(res, fgsea_of(ranks, collections, c(15, 500)))
})
