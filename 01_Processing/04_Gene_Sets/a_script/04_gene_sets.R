# Every protein grouping the later steps test: the pathway collections trimmed to TEST_WINDOW
# detected genes, GO Slim compartments, CORUM complexes, STRING clusters, the literature and ROS
# sets, the GO:CC sets 02_Composition scores, and every detected protein's memberships. Hallmark or
# Reactome names the clusters. None of this looks at the samples.

source(here::here("00_Setup", "Shared_functions", "helpers.R"))

out <- stage_paths("01_Processing", "04_Gene_Sets", reports = FALSE)
MIN_GROUP_SIZE <- 5
inputs <- c(
  mitocarta = input_path("Mouse.MitoCarta3.0.xls"),
  corum = input_path("corum_complete.txt"),
  proteins = output_path("01_Processing", "02_Quantification", "proteins.rds")
)

quant <- readRDS(inputs[["proteins"]])
proteins <- quant$proteins
gene <- first_symbol(proteins$genes$Genes)
detected <- setdiff(unique(gene), c("", NA))
# enrichVolcano maps accessions to symbols itself, so the tested window counts the genes it ranks.
detected_in <- map(quant$universes, \(keep) {
  da <- enrichVolcano::as_da(
    tibble(
      protein = rownames(proteins)[keep], gene = gene[keep], logFC = 0, t = 0, P.Value = 1,
      adj.P.Val = 1, abundance = 0
    ),
    contrast = "none", species = "Mus musculus"
  )
  setdiff(unique(da$gene), c("", NA))
})

full <- enrichVolcano::load_gene_sets(c("Hallmark", "Reactome", "GO:BP"), species = "Mus musculus")
# KEGG LEGACY is human-only in MSigDB; msigdbr maps it to mouse orthologs, as it does every other
# collection here. enrichVolcano offers only KEGG MEDICUS, so this one is read directly.
kegg <- msigdbr::msigdbr(
  species = "Mus musculus", collection = "C2", subcollection = "CP:KEGG_LEGACY"
) |>
  distinct(gs_name, gene_symbol)
kegg <- split(kegg$gene_symbol, kegg$gs_name)
mitocarta <- readxl::read_excel(inputs[["mitocarta"]], sheet = 4)
mito <- list(MitoCarta = set_names(
  str_split(mitocarta$Genes, ",\\s*"),
  paste0("MITOCARTA_", set_id(mitocarta$MitoPathway))
))

# The tested lists: a set enters when its detected genes in the universe fall inside TEST_WINDOW,
# the window enrichVolcano applies to the ranked genes, so fgsea and singscore test the same sets.
in_window <- function(sets, universe, window = TEST_WINDOW[[universe]]) {
  n <- map_int(sets, \(s) length(intersect(s, detected_in[[universe]])))
  sets[n >= window[1] & n <= window[2]]
}
# Reactome's disease and infection branch is left out of the tested sets and of cluster names.
REACTOME_DISEASE <- paste0(
  "INFECTION|INFECTIOUS|DISEASE|VIRUS|VIRAL|CANCER|BACTERIAL|LEISHMANIA|SARS_COV|HIV|",
  "INFLUENZA|DEFECTIVE|MUTANT|VARIANT"
)
reactome <- full$Reactome[!str_detect(names(full$Reactome), REACTOME_DISEASE)]
tested <- list(
  full = list(
    `GO:BP` = in_window(full[["GO:BP"]], "full"), Reactome = in_window(reactome, "full"),
    Hallmark = in_window(full$Hallmark, "full"), KEGG = in_window(kegg, "full")
  ),
  mito = list(MitoCarta = in_window(mito$MitoCarta, "mito"))
)

# GO Slim from the obo file enrichVolcano pins, so both use one definition of the slim.
slim <- GSEABase::ids(GSEABase::getOBOCollection(
  system.file("extdata", "goslim_generic.obo.gz", package = "enrichVolcano")
))
slim_ontology <- AnnotationDbi::Ontology(slim)
slim_bp <- slim[slim_ontology %in% "BP"]
slim_name <- AnnotationDbi::Term(slim_bp)

# Each compartment holds the genes annotated to it or any descendant.
cc <- suppressMessages(AnnotationDbi::select(org.Mm.eg.db::org.Mm.eg.db,
  keys = slim[slim_ontology %in% "CC"], columns = "SYMBOL", keytype = "GOALL"
)) |>
  distinct(go_id = GOALL, gene = SYMBOL) |>
  filter(!is.na(gene)) |>
  mutate(set = paste0("GOSLIM_", set_id(AnnotationDbi::Term(go_id))))
compartments <- list(Compartments = split(cc$gene, cc$set))

# msigdbr 26.1 keeps the mouse orthologs of the genes in a session's first collection and reuses
# them for every later collection, so a mouse GO:CC call here would keep only genes that are also
# in Hallmark. The human sets are mapped with babelgene on Ensembl IDs instead, as msigdbr maps
# them in a fresh session.
go_cc <- msigdbr::msigdbr(species = "Homo sapiens", collection = "C5", subcollection = "GO:CC") |>
  filter(gs_name %in% COMPOSITION_SETS)
go_cc_mouse <- babelgene::orthologs(unique(go_cc$db_ensembl_gene), species = "Mus musculus") |>
  distinct(db_ensembl_gene = human_ensembl, gene = symbol) |>
  inner_join(go_cc, by = "db_ensembl_gene", relationship = "many-to-many")
composition <- map(COMPOSITION_SETS, \(s) sort(unique(go_cc_mouse$gene[go_cc_mouse$gs_name == s])))

go_ids <- msigdbr::msigdbr(species = "Mus musculus", collection = "C5", subcollection = "GO:BP") |>
  distinct(term = gs_name, go_id = gs_exact_source)
ancestors <- as.list(GO.db::GOBPANCESTOR)
goslim <- go_ids |>
  filter(term %in% names(full[["GO:BP"]])) |>
  mutate(slim = map_chr(go_id, \(id) {
    hit <- intersect(c(id, ancestors[[id]]), slim_bp)
    paste(sort(slim_name[hit]), collapse = "; ")
  }))

# CORUM 5.3 (Tsitsiridis et al. 2023, NAR; release 2026-04-14), every mammalian complex. Mouse
# subunits are used as named; rat, bovine, dog and pig subunits go to their human orthologs and
# every human symbol to its mouse ortholog (babelgene, HCOP); species babelgene lacks and the
# generic "Mammalia" entries carry human-style symbols and are read as human. A complex is kept
# when at least five subunits are detected here; identical detected member sets are kept once.
BABELGENE_SPECIES <- c(
  Rat = "Rattus norvegicus", Bovine = "Bos taurus", Dog = "Canis lupus familiaris",
  Pig = "Sus scrofa"
)
corum <- readr::read_tsv(inputs[["corum"]], show_col_types = FALSE) |>
  transmute(complex_id, complex_name, organism, gene = str_split(subunits_gene_name, ";")) |>
  unnest(gene) |>
  filter(!is.na(gene), gene != "")
to_human <- imap(BABELGENE_SPECIES, \(species, organism) {
  genes <- unique(corum$gene[corum$organism == organism])
  babelgene::orthologs(genes, species = species, human = FALSE) |>
    distinct(organism = organism, gene = symbol, human = human_symbol)
}) |>
  list_rbind()
corum <- corum |>
  left_join(to_human, by = c("organism", "gene"), relationship = "many-to-many") |>
  mutate(human = if_else(organism == "Mouse", NA_character_, coalesce(human, str_to_upper(gene))))
to_mouse <- babelgene::orthologs(
  unique(na.omit(corum$human)),
  species = "Mus musculus", human = TRUE
) |>
  distinct(human = human_symbol, mouse = symbol)
complex_members <- corum |>
  left_join(to_mouse, by = "human", relationship = "many-to-many") |>
  mutate(mouse = if_else(organism == "Mouse", gene, mouse)) |>
  filter(mouse %in% detected) |>
  distinct(complex_id, complex_name, organism, mouse) |>
  summarise(members = list(sort(unique(mouse))), .by = c(complex_id, complex_name, organism)) |>
  filter(lengths(members) >= MIN_GROUP_SIZE) |>
  arrange(complex_id) |>
  distinct(members, .keep_all = TRUE) |>
  mutate(set = paste0(
    "CORUM_",
    set_id(if_else(
      is.na(complex_name) | complex_name == "", paste("complex", complex_id), complex_name
    )),
    "_", complex_id
  ))
complexes <- list(CORUM = set_names(complex_members$members, complex_members$set))

# STRING v12 network among the detected proteins (mouse, score >= 400), clustered by walktrap;
# clusters of at least five proteins. map() and get_clusters() read the copies in
# 00_Setup/Input/STRING_v12, but STRINGdb$new() contacts string-db.org every time it is built.
stringdb <- STRINGdb::STRINGdb$new(
  version = "12.0", species = 10090, score_threshold = 400, network_type = "full",
  input_directory = input_path("STRING_v12")
)
string_map <- stringdb$map(data.frame(gene = detected), "gene", removeUnmappedRows = TRUE)
string_clusters <- stringdb$get_clusters(unique(string_map$STRING_id), algorithm = "walktrap") |>
  map(\(ids) sort(unique(string_map$gene[string_map$STRING_id %in% ids]))) |>
  keep(\(g) length(g) >= MIN_GROUP_SIZE)
# A cluster's name: its most over-represented Hallmark or Reactome term (fgsea::fora against the
# detected proteome) when that term reaches FDR <= 0.05, else "unannotated", so no cluster is
# named by a chance hit.
label_sets <- unlist(unname(full[c("Hallmark", "Reactome")]), recursive = FALSE)
disease <- str_detect(names(label_sets), paste0("^REACTOME_.*(", REACTOME_DISEASE, ")"))
label_sets <- label_sets[!disease]
cluster_labels <- map(string_clusters, \(g) {
  top <- fgsea::fora(label_sets, g, detected,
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
  mutate(
    label_id = str_remove(str_to_upper(label), "^(HALLMARK|REACTOME)_") |>
      str_trunc(40, ellipsis = ""),
    .after = label
  )
clusters <- list(STRING = set_names(
  string_clusters,
  sprintf("STRING_%02d_%s", seq_along(string_clusters), cluster_labels$label_id)
))

# Named before any result is read, and reported whatever they show.
ROS_SETS <- c(
  "HALLMARK_REACTIVE_OXYGEN_SPECIES_PATHWAY", "GOBP_RESPONSE_TO_OXIDATIVE_STRESS",
  "GOBP_CELLULAR_RESPONSE_TO_OXIDATIVE_STRESS", "GOBP_REACTIVE_OXYGEN_SPECIES_METABOLIC_PROCESS",
  "GOBP_CELLULAR_RESPONSE_TO_REACTIVE_OXYGEN_SPECIES",
  "REACTOME_DETOXIFICATION_OF_REACTIVE_OXYGEN_SPECIES", "MITOCARTA_ROS_AND_GLUTATHIONE_METABOLISM"
)
# Named on 2026-10-05 from the PAS literature, after the first contrast results had been seen,
# so they are literature-informed rather than a priori; every one is reported whatever it shows.
# Burke et al. 2026 (Nat Commun, PMID 42431880): PAS preserves muscle "by enhancing cellular
# energy status and translational capacity". Wang et al. 2019 (EMBO Rep, PMID 31318145):
# succinate shifts fibres towards oxidative metabolism through SUCNR1 and lowers glycolysis.
LITERATURE_SETS <- tribble(
  ~set, ~hypothesis, ~expected,
  "HALLMARK_OXIDATIVE_PHOSPHORYLATION", "Energy status", "up",
  "MITOCARTA_TCA_CYCLE", "Energy status", "up",
  "MITOCARTA_FATTY_ACID_OXIDATION", "Energy status", "up",
  "GOBP_CYTOPLASMIC_TRANSLATION", "Translational capacity", "up",
  "REACTOME_EUKARYOTIC_TRANSLATION_ELONGATION", "Translational capacity", "up",
  "HALLMARK_MTORC1_SIGNALING", "Translational capacity", "up",
  "MITOCARTA_MITOCHONDRIAL_CENTRAL_DOGMA", "Translational capacity", "up",
  "HALLMARK_GLYCOLYSIS", "Oxidative fibre shift", "down",
  "REACTOME_STRIATED_MUSCLE_CONTRACTION", "Oxidative fibre shift", "up",
  "GOBP_PROTEASOME_MEDIATED_UBIQUITIN_DEPENDENT_PROTEIN_CATABOLIC_PROCESS",
  "Atrophy defence", "down",
  "REACTOME_AUTOPHAGY", "Atrophy defence", "down",
  "MITOCARTA_LYSINE_METABOLISM", "Pipecolate handling", "unclear"
) |>
  bind_rows(tibble(set = ROS_SETS, hypothesis = "ROS (named in advance)", expected = "unclear"))
all_sets <- unlist(unname(c(full, mito)), recursive = FALSE)
literature_sets <- all_sets[intersect(LITERATURE_SETS$set, names(all_sets))]

collections <- c(full, list(KEGG = kegg), mito, compartments, complexes, clusters)
# Compartments are tested as a side list in 03_Enrichment, on its window; every kept complex and
# cluster is scored and tested in 01_Fit.
side_window <- side_list_size(length(detected_in$full))$compartments
tested_names <- c(
  unlist(map(tested, \(u) map(u, names))), names(literature_sets),
  names(in_window(compartments$Compartments, "full", side_window))
)
catalog <- collections |>
  imap(\(sets, db) {
    tibble(
      collection = db, set = names(sets), size = lengths(sets),
      detected = map_int(sets, \(s) sum(s %in% detected)),
      tested = set %in% tested_names | db %in% c("CORUM", "STRING")
    )
  }) |>
  list_rbind() |>
  left_join(select(goslim, set = term, go_id, slim), by = "set")

# Every detected protein and each tested group it belongs to; a protein inherits its first gene
# symbol's memberships. Long for filtering, wide for reading.
groups <- c(tested$full, tested$mito, compartments, complexes, clusters)
protein_genes <- tibble(
  protein = rownames(proteins), gene = gene, is_mito = proteins$genes$is_mito
) |>
  filter(!is.na(gene), gene != "")
membership <- groups |>
  imap(\(sets, db) {
    tibble(
      collection = db, term = rep(names(sets), lengths(sets)),
      gene = unlist(sets, use.names = FALSE)
    )
  }) |>
  list_rbind() |>
  distinct() |>
  inner_join(protein_genes, by = "gene", relationship = "many-to-many") |>
  select(protein, gene, is_mito, collection, term) |>
  arrange(gene, protein, collection, term)
membership_wide <- membership |>
  summarise(
    n = n(), sets = paste(term, collapse = "; "),
    .by = c(protein, gene, is_mito, collection)
  ) |>
  pivot_wider(names_from = collection, values_from = c(n, sets), values_fill = list(n = 0L)) |>
  right_join(protein_genes, by = c("protein", "gene", "is_mito")) |>
  mutate(across(starts_with("n_"), \(x) coalesce(x, 0L))) |>
  select(
    protein, gene, is_mito,
    map(names(groups), \(db) paste0(c("n_", "sets_"), db)) |> unlist()
  ) |>
  arrange(gene, protein)
versions <- c(
  map_chr(attr(full, "versions"), as.character),
  CORUM = "5.3, released 2026-04-14, all mammalian complexes",
  STRING = "12.0, score >= 400, walktrap"
)

saveRDS(
  list(
    full = full, tested = tested, compartments = compartments, complexes = complexes,
    clusters = clusters, goslim = goslim,
    literature = LITERATURE_SETS, literature_sets = literature_sets, composition = composition
  ),
  file.path(out$data, "gene_sets.rds")
)
write_workbook(
  list(
    catalog = catalog,
    membership = membership_wide,
    corum = transmute(complex_members, set, complex_name, organism,
      detected = lengths(members), members = map_chr(members, \(g) paste(g, collapse = ";"))
    ),
    string_clusters = mutate(cluster_labels, set = names(clusters$STRING), .before = 1),
    literature_sets = LITERATURE_SETS,
    versions = enframe(versions, "source", "version")
  ),
  c(
    paste(
      "Every set: collection, size (genes listed), detected, whether tested, GO ID and GO Slim",
      "ancestors."
    ),
    "Every detected protein: count and names of the tested groups it belongs to, per collection.",
    "CORUM complexes with at least five detected subunits, and those subunits.",
    "STRING clusters: size, best over-represented term (FDR <= 0.05) and members.",
    paste(
      "Literature-informed sets (chosen after the first contrast results, all reported),",
      "hypothesis, expectation."
    ),
    "Gene-set sources and versions."
  ),
  out$workbook
)

count(catalog, collection, tested)
