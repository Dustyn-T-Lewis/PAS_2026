# Checks whether the proteins PAS changes sit in the same complexes, read three ways from the 01_Fit
# results, per sex. Complexes: the CORUM complexes whose mouse-level score differs in a comparison
# contrast (p <= ALPHA), repeats folded into the strongest (fold_overlapping()), with every measured
# member's protein result. Networks: the proteins at p <= ALPHA joined by STRING v12 physical links
# (score >= SCORE) among the detected proteins, and whether they share more links than
# degree-matched draws (degree_matched_links()), for all, higher and lower proteins. Each linked
# group of GROUP_MIN or more is titled with the GO cellular component that the most of its proteins
# share, at least two, ranked by fgsea::fora against the detected proteins; the titles carry no p
# value. The draws shuffle proteins with the mice held fixed, so they describe how the changed
# proteins are arranged and add no evidence that PAS changed them. A gene measured as several
# protein groups is represented by the most abundant.

source(here::here("00_Setup", "Shared_functions", "helpers.R"))

SCORE <- 700
DRAWS <- 2000
SHARED <- 0.5
GROUP_MIN <- 3

out <- stage_paths("02_Statistics", "06_Networks")
string <- input_path("references", "string_v12")
fit <- readRDS(output_path("02_Statistics", "01_Fit", "fit.rds"))
gene_sets <- readRDS(output_path("01_Processing", "04_Gene_Sets", "gene_sets.rds"))

proteins <- fit$protein_contrasts |>
  filter(universe == "full", contrast %in% SEX_CONTRASTS, !is.na(gene), gene != "") |>
  filter(one_per_gene(feature, gene, AveExpr), .by = contrast) |>
  mutate(
    pellets = if_else(
      contrast == SEX_CONTRASTS[["female"]], detected_VEH_F + detected_PAS_F,
      detected_VEH_M + detected_PAS_M
    ),
    seen = pellets >= MIN_PELLETS
  ) |>
  select(contrast, gene, logFC, ci_low, ci_high, P.Value, adj.P.Val, pi_score, pellets, seen)

members <- gene_sets$complexes$CORUM
scores <- filter(fit$score_contrasts, level == "complex", contrast %in% COMPARISON_CONTRASTS)
strongest <- scores |>
  summarise(best_p = min(P.Value), .by = feature) |>
  filter(best_p <= ALPHA) |>
  arrange(best_p)
complexes <- strongest |>
  transmute(set = feature, folded_into = fold_overlapping(members[set], SHARED)[set]) |>
  left_join(
    select(scores, set = feature, contrast, members, logFC, ci_low, ci_high, P.Value, adj.P.Val),
    by = "set"
  )
complex_members <- enframe(members[unique(complexes$folded_into)], "set", "gene") |>
  unnest(gene) |>
  inner_join(proteins, by = "gene", relationship = "many-to-many")

# Genes to STRING proteins through STRING's alias table (STRINGdb::map, read from the local copy),
# which also finds genes renamed since STRING's preferred names were set.
stringdb <- STRINGdb::STRINGdb$new(
  version = "12.0", species = 10090, score_threshold = SCORE, network_type = "physical",
  input_directory = string
)
string_ids <- stringdb$map(
  data.frame(gene = unique(proteins$gene)), "gene",
  removeUnmappedRows = TRUE
)
detected <- string_ids$gene
links <- readr::read_delim(
  file.path(string, "10090.protein.physical.links.v12.0.txt.gz"),
  delim = " ", show_col_types = FALSE
) |>
  filter(combined_score >= SCORE) |>
  transmute(
    from = string_ids$gene[match(protein1, string_ids$STRING_id)],
    to = string_ids$gene[match(protein2, string_ids$STRING_id)],
    score = combined_score
  ) |>
  filter(!is.na(from), !is.na(to), from < to)

# Links (from, to) with both ends among genes, and that count against draws of as many genes from
# the universe matched on degree: each gene is replaced by one from its own tenth of the
# universe's link counts, so a set of well-connected proteins cannot look connected for that
# reason alone. p is the share of draws with at least as many links.
degree_matched_links <- function(genes, universe, links, draws, bins = 10) {
  links_among <- \(genes) sum(links$from %in% genes & links$to %in% genes)
  degree <- table(factor(c(links$from, links$to), levels = universe))
  bin <- set_names(dplyr::ntile(as.numeric(degree), bins), universe)
  pools <- split(universe, bin)
  need <- table(bin[genes])
  observed <- links_among(genes)
  null <- replicate(draws, {
    links_among(unlist(imap(need, \(n, b) pools[[b]][sample.int(length(pools[[b]]), n)])))
  })
  tibble(
    proteins = length(genes), links = observed, expected = mean(null),
    p = (sum(null >= observed) + 1) / (draws + 1)
  )
}

changed <- proteins |>
  filter(P.Value <= ALPHA, gene %in% detected) |>
  mutate(direction = if_else(logFC > 0, "higher", "lower"))
set.seed(SEED)
link_density <- changed |>
  reframe(
    bind_rows(
      all = degree_matched_links(gene, detected, links, DRAWS),
      higher = degree_matched_links(gene[direction == "higher"], detected, links, DRAWS),
      lower = degree_matched_links(gene[direction == "lower"], detected, links, DRAWS),
      .id = "proteins_tested"
    ),
    .by = contrast
  ) |>
  rename(links_expected = expected) |>
  mutate(ratio = links / links_expected)

# One sex's network: the changed proteins in linked groups of GROUP_MIN or more, each group titled
# by its top GO cellular component (overlap of two or more).
network_of <- function(hits) {
  net <- igraph::graph_from_data_frame(
    filter(links, from %in% hits$gene, to %in% hits$gene),
    directed = FALSE, vertices = select(hits, gene)
  )
  parts <- igraph::components(net)
  net <- igraph::induced_subgraph(net, which(parts$csize[parts$membership] >= GROUP_MIN))
  group <- igraph::components(net)$membership
  genes <- split(igraph::V(net)$name, group)
  titles <- imap(genes, \(g, k) {
    fgsea::fora(gene_sets$cellular_components, g, detected, minSize = 3, maxSize = 500) |>
      filter(overlap >= 2) |>
      slice_min(pval, n = 1, with_ties = FALSE) |>
      transmute(
        linked_group = as.integer(k), title = pathway, in_group = overlap, group_size = length(g)
      )
  }) |>
    list_rbind()
  list(
    graph = net,
    nodes = left_join(
      tibble(gene = igraph::V(net)$name, linked_group = group), titles,
      by = "linked_group"
    )
  )
}
networks <- map(SEX_CONTRASTS, \(cn) network_of(filter(changed, contrast == cn)))
nodes <- map(networks, "nodes") |>
  list_rbind(names_to = "sex") |>
  mutate(contrast = SEX_CONTRASTS[sex]) |>
  left_join(proteins, by = c("contrast", "gene"))
edges <- map(networks, \(n) as_tibble(igraph::as_data_frame(n$graph))) |>
  list_rbind(names_to = "sex")

open_report(out, 8, 6)
iwalk(networks, \(n, sex) {
  plot(n$graph,
    vertex.size = 6, vertex.label.cex = 0.5, vertex.label.color = "black",
    vertex.color = "grey85", main = paste("Linked groups,", sex)
  )
})
invisible(dev.off())

saveRDS(
  list(
    complexes = complexes, complex_members = complex_members, density = link_density, nodes = nodes,
    edges = edges,
    mapped = c(
      detected = n_distinct(proteins$gene), in_string = length(detected), links = nrow(links)
    )
  ),
  file.path(out$data, "networks.rds")
)
write_workbook(
  list(
    complexes = complexes, complex_members = complex_members, density = link_density, nodes = nodes,
    edges = edges
  ),
  c(
    str_glue(
      "CORUM complexes with mouse-level score p ≤ {ALPHA} in a comparison contrast (01_Fit), the ",
      "complex each folds into (sharing ≥ {SHARED} of the smaller one's members) and its score ",
      "difference (logFC, with its 95% interval) in each contrast."
    ),
    str_glue(
      "Every measured member of each kept complex with its protein result in each sex; pellets,",
      "those of that sex (of ten) in which it was detected; seen, at least {MIN_PELLETS}."
    ),
    str_glue(
      "STRING v12 physical links (score ≥ {SCORE}) among the proteins at p ≤ {ALPHA} per sex, ",
      "against {DRAWS} degree-matched draws from the detected proteins."
    ),
    str_glue(
      "Proteins in linked groups of {GROUP_MIN} or more: the group, its title (the GO cellular ",
      "component holding most of it, fgsea::fora against the detected proteins) and the protein ",
      "result."
    ),
    "The physical links drawn, per sex."
  ),
  out$workbook
)
