# Do the proteins PAS changes sit in the same complexes? Three readings of the 01_Fit results, per
# sex. Complexes: the CORUM complexes whose mouse-level score differs in a comparison contrast
# (p <= ALPHA), repeats folded into the strongest (fold_overlapping()), with every measured
# member's protein result. Networks: the proteins at p <= ALPHA joined by STRING v12 physical
# links (score >= SCORE) among the detected proteins, and whether they share more links than
# degree-matched draws (degree_matched_links()), for all, higher and lower proteins. Modules:
# Louvain clusters of each network's linked groups of GROUP_MIN or more, each tested for
# over-representation of the GO:BP sets among the detected proteins (fgsea::fora, BH within sex);
# a module is named by its strongest set. The draws and the over-representation shuffle proteins,
# not mice, so they describe how the changed proteins are arranged and add no evidence that PAS
# changed them.

source(here::here("00_Setup", "Shared_functions", "helpers.R"))

SCORE <- 700
DRAWS <- 2000
SHARED <- 0.5
GROUP_MIN <- 3

out <- stage_paths("02_Statistics", "06_Networks")
string <- input_path("references", "string_v12")
fit <- readRDS(output_path("02_Statistics", "01_Fit", "fit.rds"))
gene_sets <- readRDS(output_path("01_Processing", "04_Gene_Sets", "gene_sets.rds"))
grDevices::cairo_pdf(
  file.path(out$reports, "06_networks.pdf"),
  width = 8, height = 6, onefile = TRUE
)

proteins <- fit$protein_contrasts |>
  filter(universe == "full", contrast %in% SEX_CONTRASTS, !is.na(gene), gene != "") |>
  slice_min(P.Value, n = 1, by = c(contrast, gene), with_ties = FALSE) |>
  mutate(pellets = if_else(
    contrast == SEX_CONTRASTS[["female"]], detected_VEH_F + detected_PAS_F,
    detected_VEH_M + detected_PAS_M
  )) |>
  select(contrast, gene, logFC, ci_low, ci_high, P.Value, adj.P.Val, pi_score, pellets)

members <- map(gene_sets$complexes$CORUM, unique)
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

ids <- readr::read_tsv(
  file.path(string, "10090.protein.info.v12.0.txt.gz"),
  show_col_types = FALSE
) |>
  select(id = 1, gene = preferred_name)
detected <- intersect(unique(proteins$gene), ids$gene)
links <- readr::read_delim(
  file.path(string, "10090.protein.physical.links.v12.0.txt.gz"),
  delim = " ", show_col_types = FALSE
) |>
  filter(combined_score >= SCORE) |>
  transmute(
    from = ids$gene[match(protein1, ids$id)], to = ids$gene[match(protein2, ids$id)],
    score = combined_score
  ) |>
  filter(from %in% detected, to %in% detected, from < to)

changed <- proteins |>
  filter(P.Value <= ALPHA, gene %in% detected) |>
  mutate(direction = if_else(logFC > 0, "higher", "lower"))
set.seed(SEED)
density <- changed |>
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

network_of <- function(hits) {
  net <- igraph::graph_from_data_frame(
    filter(links, from %in% hits$gene, to %in% hits$gene),
    directed = FALSE, vertices = select(hits, gene)
  )
  groups <- igraph::components(net)
  net <- igraph::induced_subgraph(net, which(groups$csize[groups$membership] >= GROUP_MIN))
  set.seed(SEED)
  module <- as.integer(igraph::membership(igraph::cluster_louvain(net, weights = NA)))
  module[as.integer(table(module)[as.character(module)]) < GROUP_MIN] <- NA
  list(
    nodes = tibble(gene = igraph::V(net)$name, module = match(module, unique(na.omit(module)))),
    edges = as_tibble(igraph::as_data_frame(net))
  )
}
networks <- map(SEX_CONTRASTS, \(cn) network_of(filter(changed, contrast == cn)))
nodes <- map(networks, "nodes") |>
  list_rbind(names_to = "sex") |>
  mutate(
    contrast = SEX_CONTRASTS[sex],
    module = if_else(is.na(module), NA, paste0(str_to_upper(str_sub(sex, 1, 1)), module))
  ) |>
  left_join(proteins, by = c("contrast", "gene"))
edges <- list_rbind(map(networks, "edges"), names_to = "sex")

pathways <- gene_sets$tested$full[["GO:BP"]]
module_pathways <- nodes |>
  filter(!is.na(module)) |>
  reframe(
    as_tibble(fgsea::fora(pathways, gene, detected, minSize = 5)) |>
      transmute(
        set = pathway, p = pval, in_module = overlap, size, module_size = length(gene),
        module_genes = paste(sort(gene), collapse = ", ")
      ),
    .by = c(sex, module)
  ) |>
  filter(in_module >= 2) |>
  mutate(padj = p.adjust(p, "BH"), .by = sex) |>
  arrange(sex, module, p) |>
  mutate(top = row_number() == 1, .by = c(sex, module))

walk(SEX_CONTRASTS, \(cn) {
  graph <- igraph::graph_from_data_frame(
    filter(edges, sex == names(SEX_CONTRASTS)[SEX_CONTRASTS == cn])[c("from", "to")],
    directed = FALSE
  )
  plot(graph,
    vertex.size = 6, vertex.label.cex = 0.5, vertex.label.color = "black",
    vertex.color = "grey85", main = paste("Linked groups,", CONTRAST_LABELS[[cn]])
  )
})
invisible(grDevices::dev.off())

saveRDS(
  list(
    complexes = complexes, complex_members = complex_members, density = density, nodes = nodes,
    edges = edges, module_pathways = module_pathways,
    mapped = c(
      detected = n_distinct(proteins$gene), in_string = length(detected), links = nrow(links)
    )
  ),
  file.path(out$data, "networks.rds")
)
write_workbook(
  list(
    complexes = complexes, complex_members = complex_members, density = density, nodes = nodes,
    edges = edges, module_pathways = module_pathways
  ),
  c(
    str_glue(
      "CORUM complexes with mouse-level score p ≤ {ALPHA} in a comparison contrast (01_Fit), the ",
      "complex each folds into (sharing ≥ {SHARED} of the smaller one's members) and its score ",
      "difference (logFC, with its 95% interval) in each contrast."
    ),
    paste(
      "Every measured member of each kept complex with its protein result in each sex; pellets,",
      "those of that sex (of ten) in which it was detected."
    ),
    str_glue(
      "STRING v12 physical links (score ≥ {SCORE}) among the proteins at p ≤ {ALPHA} per sex, ",
      "against {DRAWS} degree-matched draws from the detected proteins."
    ),
    str_glue(
      "Proteins in linked groups of {GROUP_MIN} or more, their Louvain module and protein result."
    ),
    "The physical links drawn, per sex.",
    str_glue(
      "Over-representation of GO:BP sets in each module among the detected ",
      "proteins (fgsea::fora, BH within sex, sets with two or more module proteins); top marks ",
      "each module's strongest set."
    )
  ),
  out$workbook
)
