# Builds every protein grouping the later steps test: the pathway collections trimmed to
# TEST_WINDOW detected genes, GO Slim compartments, CORUM complexes, the literature and ROS
# sets and the GO:CC sets 02_Composition scores. It reads which genes were detected and no
# abundance.
# Inputs: 02_Quantification's proteins.rds; MSigDB, MitoCarta 3.0 and CORUM 5.3.
# Outputs: c_data/gene_sets.rds and the workbook.

source(here::here("00_Setup", "Shared_functions", "helpers.R"))

out <- stage_paths("01_Processing", "04_Gene_Sets", reports = FALSE)
MIN_GROUP_SIZE <- 5
# Pellet composition sets for 02_Composition. MSigDB 2026.1 carries no myofibril, sarcoplasmic
# reticulum or collagen-containing ECM set, so the nearest set it does carry stands in for each.
COMPOSITION_SETS <- c(
  go_muscle_fiber = "GOCC_CONTRACTILE_MUSCLE_FIBER",
  go_sr_membrane = "GOCC_SARCOPLASMIC_RETICULUM_MEMBRANE",
  go_blood = "GOCC_BLOOD_MICROPARTICLE",
  go_basement = "GOCC_BASEMENT_MEMBRANE",
  go_myelin = "GOCC_MYELIN_SHEATH"
)
# Set names in MSigDB style: upper case, runs of other characters as one underscore.
set_id <- \(x) str_to_upper(str_replace_all(x, "[^A-Za-z0-9]+", "_"))

quant <- readRDS(output_path("01_Processing", "02_Quantification", "proteins.rds"))
proteins <- quant$proteins
gene <- first_symbol(proteins$genes$Genes)
detected_in <- map(quant$universes, \(keep) setdiff(unique(gene[keep]), c("", NA)))
detected <- detected_in$full

full <- enrichVolcano::load_gene_sets(c("Hallmark", "Reactome", "GO:BP"), species = "Mus musculus")
# KEGG LEGACY is human-only in MSigDB; msigdbr maps it to mouse orthologs, as it does every other
# collection here. enrichVolcano offers only KEGG MEDICUS, so this one is read directly.
kegg <- msigdbr::msigdbr(
  species = "Mus musculus", collection = "C2", subcollection = "CP:KEGG_LEGACY"
) |>
  distinct(gs_name, gene_symbol)
kegg <- split(kegg$gene_symbol, kegg$gs_name)
mitocarta <- readxl::read_excel(input_path("references", "mouse_mitocarta_3.0.xls"), sheet = 4)
mito <- list(MitoCarta = set_names(
  str_split(mitocarta$Genes, ",\\s*"),
  paste0("MITOCARTA_", set_id(mitocarta$MitoPathway))
))

# The tested lists: a set enters when its detected genes in the universe fall inside TEST_WINDOW.
# fgsea and singscore both name a protein by its first DIA-NN symbol, so they test the same sets.
in_window <- function(sets, universe, window = TEST_WINDOW[[universe]]) {
  n <- map_int(sets, \(s) length(intersect(s, detected_in[[universe]])))
  sets[n >= window[1] & n <= window[2]]
}
# Reactome's disease and infection branch is left out of the tested sets.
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

# Each compartment holds the genes annotated to it or any descendant.
cc_slim <- slim[AnnotationDbi::Ontology(GO.db::GOTERM[slim]) %in% "CC"]
compartment_genes <- AnnotationDbi::select(org.Mm.eg.db::org.Mm.eg.db,
  keys = cc_slim, columns = "SYMBOL", keytype = "GOALL"
) |>
  distinct(go_id = GOALL, gene = SYMBOL) |>
  filter(!is.na(gene)) |>
  mutate(set = paste0("GOSLIM_", set_id(AnnotationDbi::Term(GO.db::GOTERM[go_id]))))
compartments <- list(Compartments = split(compartment_genes$gene, compartment_genes$set))

# GO cellular components: the composition sets 02_Composition scores, and the whole collection,
# which titles 06_Networks' groups of physically linked proteins.
go_cc <- msigdbr::msigdbr(species = "Mus musculus", collection = "C5", subcollection = "GO:CC") |>
  distinct(gs_name, gene_symbol)
cellular_components <- split(go_cc$gene_symbol, go_cc$gs_name)
composition <- map(COMPOSITION_SETS, \(s) sort(unique(cellular_components[[s]])))

# CORUM 5.3 (Tsitsiridis et al. 2023, NAR; release 2026-04-14), every mammalian complex. Mouse
# subunits are used as named; rat, bovine, dog and pig subunits go to their human orthologs and
# every human symbol to its mouse ortholog (babelgene, HCOP); species babelgene lacks and the
# generic "Mammalia" entries carry human-style symbols and are read as human. A complex is kept
# when at least five subunits are detected here; identical detected member sets are kept once.
BABELGENE_SPECIES <- c(
  Rat = "Rattus norvegicus", Bovine = "Bos taurus", Dog = "Canis lupus familiaris",
  Pig = "Sus scrofa"
)
corum <- readr::read_tsv(input_path("references", "corum_5.3.txt"), show_col_types = FALSE) |>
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

# Named before any result is read, and reported whatever they show.
ROS_SETS <- c(
  "HALLMARK_REACTIVE_OXYGEN_SPECIES_PATHWAY", "GOBP_RESPONSE_TO_OXIDATIVE_STRESS",
  "GOBP_CELLULAR_RESPONSE_TO_OXIDATIVE_STRESS", "GOBP_REACTIVE_OXYGEN_SPECIES_METABOLIC_PROCESS",
  "GOBP_CELLULAR_RESPONSE_TO_REACTIVE_OXYGEN_SPECIES",
  "REACTOME_DETOXIFICATION_OF_REACTIVE_OXYGEN_SPECIES", "MITOCARTA_ROS_AND_GLUTATHIONE_METABOLISM"
)
# Named on 2026-10-05 from the PAS literature, after the first contrast results had been seen.
# Every one is reported whatever it shows.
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
print(count(LITERATURE_SETS, hypothesis, found = set %in% names(all_sets)))
literature_sets <- all_sets[LITERATURE_SETS$set]

versions <- c(
  map_chr(attr(full, "versions"), as.character),
  CORUM = "5.3, released 2026-04-14, all mammalian complexes"
)

print(lengths(c(tested$full, tested$mito, compartments, complexes)))
saveRDS(
  list(
    tested = tested, compartments = compartments, complexes = complexes,
    literature = LITERATURE_SETS, literature_sets = literature_sets, composition = composition,
    cellular_components = cellular_components
  ),
  file.path(out$data, "gene_sets.rds")
)
write_workbook(
  list(
    corum = transmute(complex_members, set, complex_name, organism,
      detected = lengths(members), members = map_chr(members, \(g) paste(g, collapse = ";"))
    ),
    literature_sets = LITERATURE_SETS,
    versions = enframe(versions, "source", "version")
  ),
  out$workbook
)
