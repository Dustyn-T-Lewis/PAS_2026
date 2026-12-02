# The table behind each figure, HRvLR's way: c_data/Supplementary_Table_<n>.xlsx for a main figure
# and its supplements, Exploratory_Table.xlsx for an exploratory folder. Each figure script keeps
# its panels' tables in c_data/<name>.rds, a main figure's script also the full results behind it,
# and the workbook is rewritten from every such file whose script still exists: index, then one
# sheet per drawn panel, main then supplements (A_pathways, S1_A_design; a panel whose data is a
# list of tables gives one sheet per table, S1_C_effects), then the full results. Sourced by
# helpers.R after figures.R.

# What each column holds, so the index can say it once for every sheet. Columns take the house
# names (house_names()); a list column is written as its members joined by ";".
COLUMN_MEANINGS <- c(
  # Identifiers
  protein = "UniProt accession of the protein group (first listed)",
  gene = "gene symbol naming the protein",
  genes = "every gene symbol DIA-NN lists for the protein group",
  set = "gene set, complex or MitoCarta pathway ID",
  label = "the name the figure prints",
  collection = "database the set comes from",
  level = "kind of scored set: complex, pathway or STRING cluster",
  members = "measured members of the set",
  module = "co-abundance module (WGCNA colour)",
  sample_id = "mouse, as group and number",
  mouse = "mouse, as group and number",
  run = "DIA-NN run name",
  group = "treatment and sex group",
  sex = "sex",
  treatment = "PAS or vehicle (VEH)",
  universe = "full proteome (full) or MitoCarta proteins (mito)",
  contrast = "contrast tested",
  phenotype = "trait",
  model = "model A (main), B or C (pellet-content covariates)",
  variant = "processing or model variant, one choice changed from the baseline",
  figure = "the main figure whose row this is",
  key = "contrast or trait (sex: phenotype) that chose the row",
  # Rows and layout of the grids
  block = "figure block the row sits in",
  chosen_in = "contrast or trait that chose the row",
  chosen_sex = "sex whose trait association chose the row",
  column = "grid column",
  column_block = "block of grid columns: contrasts, female traits or male traits",
  section = "block of grid columns: contrasts or traits",
  shown = "TRUE where the set represents its overlap group in that test",
  selected = "TRUE in the cell that chose the row",
  in_figure_3 = "TRUE where the row is drawn in Figure 3",
  overlap_group = "group of sets sharing members within one test",
  families = "GO Slim families the set falls in",
  what = "point kind: mouse score or trait loading",
  kind = "kind of code",
  code = "code the figures print",
  meaning = "what the code stands for",
  unit = "unit",
  step = "filtering step",
  state = "with or without sv1 fitted first",
  model_term = "PERMANOVA term",
  measure = "what is measured",
  method = "normalisation method",
  status = "chosen, eligible or not eligible",
  tier = "FDR ≤ 0.05, p ≤ 0.05 or empty",
  class = "sex in which the protein reaches Π ≤ 0.05",
  hypothesis = "hypothesis that named the set",
  expected = "direction the hypothesis expected under PAS",
  nuisance = "nuisance variable",
  covariate = "covariate",
  factor = "design factor or covariate",
  component = "principal component number",
  pc = "principal component, with its share of variance",
  draw = "subsample rebuild number",
  power = "soft-threshold power",
  chosen = "TRUE for the power used",
  # Effects and tests
  logFC = "log2 fold change (contrast)",
  logFC_female = "log2 fold change, PAS against VEH in females",
  logFC_male = "log2 fold change, PAS against VEH in males",
  logFC_shrunk = "log2 fold change shrunk by ashr",
  effect = "log2 fold change (contrast) or slope per SD of the trait (association) at key",
  estimate = paste(
    "eigengene difference at the contrast (difference of differences for T×S), or slope of the",
    "eigengene or set score per SD of the trait (SD over all mice) within one sex"
  ),
  ci_low = "lower 95% confidence limit",
  ci_high = "upper 95% confidence limit",
  abundance = "mean log2 abundance across mice (a set's mean score for scored sets)",
  t = "moderated (limma) or least-squares t",
  df = "degrees of freedom",
  r_equiv = "r-equivalent of t, t / sqrt(t² + df)",
  r_group = paste(
    "Pearson r with membership of the contrast's +1 group (PAS; male for a sex contrast) over",
    "the two compared groups' mice; empty for T×S"
  ),
  r = "Pearson r",
  r_veh = "Pearson r within vehicle mice",
  r_pas = "Pearson r within PAS mice",
  p = "p-value",
  p_le_0.05 = "count at p ≤ 0.05",
  fdr = "Benjamini-Hochberg FDR",
  fdr_le_0.05 = "count at FDR ≤ 0.05",
  fdr_le_0.10 = "count at FDR ≤ 0.10",
  fdr_B = "fgsea FDR under model B",
  fdr_C = "fgsea FDR under model C",
  fdr_bc = "the larger of fdr_B and fdr_C",
  treat_p = "limma TREAT p for |log2 FC| > log2(1.2), a change beyond 1.2-fold either way",
  treat_fdr = "BH FDR of treat_p",
  lfsr = "local false sign rate (ashr)",
  pi_score = "Π, p raised to |log2 FC|; a ranking, controls no error rate",
  pi_score_female = "Π in females",
  pi_score_male = "Π in males",
  pi0 = "share of unchanged proteins (limma propTrueNull)",
  is_mito = "TRUE for a MitoCarta protein",
  detected_VEH_F = "female vehicle mice in which the protein was detected",
  detected_PAS_F = "female PAS mice in which the protein was detected",
  detected_VEH_M = "male vehicle mice in which the protein was detected",
  detected_PAS_M = "male PAS mice in which the protein was detected",
  low_detection = paste(
    "TRUE in the cell of the contrast that chose the row where a compared group detected the",
    "protein in fewer than 3 of its mice"
  ),
  NES = "fgsea normalised enrichment score",
  size = "set members tested (fgsea) or set size",
  direction = "up or down",
  leading_edge = "genes carrying the enrichment score, joined by ;",
  score_logFC = "contrast log2 FC of the set's singscore",
  score_slope = "trait slope of the set's singscore",
  score_r = "Pearson r of the set's singscore with the trait",
  score_r_veh = "score_r within vehicle mice",
  score_r_pas = "score_r within PAS mice",
  score_p = "p of the set's singscore test",
  score_fdr = "BH FDR of score_p",
  fibre_r = "within-group Pearson r with the contractile fibre score",
  fibre_p = "p of fibre_r",
  distinct_fdr_le_0.05 = "distinct sets at FDR ≤ 0.05 (one per overlap group)",
  all_fdr_le_0.05 = "all sets at FDR ≤ 0.05",
  overlap = "set members in the module",
  # Counts and values
  n = "count",
  mice = "mice",
  n_pas = "PAS mice",
  n_veh = "vehicle mice",
  tests = "proteins tested",
  up = "proteins up at p ≤ 0.05",
  down = "proteins down at p ≤ 0.05",
  chance = "value expected by chance",
  top_shared = "of the baseline's smallest-p proteins, how many stay in the variant's",
  value = "phenotype value as measured",
  pct_change = "PAS effect, % change against the same sex's vehicle",
  pct_female_vs_male = "female PAS % change against the male",
  pct_signal = "% of the starting signal kept after the step",
  pct_mito_signal = "% of protein signal from MitoCarta proteins",
  mean_pas = "PAS group mean",
  mean_veh = "vehicle group mean",
  difference = "PAS minus vehicle",
  spread = "within-group spread (lower is tighter)",
  PC1 = "first principal component",
  PC2 = "second principal component",
  r2 = "variance explained (R²)",
  f = "pseudo-F",
  before = "median |Spearman rho| across proteins before removing sv1",
  after = "median |Spearman rho| across proteins after removing sv1",
  mito_share = "% of signal from MitoCarta proteins",
  contractile_share = "% of signal from contractile proteins",
  hb = "% of signal from haemoglobin",
  go_muscle_fiber = "GO:CC contractile muscle fibre score",
  go_sr_membrane = "GO:CC sarcoplasmic reticulum membrane score",
  go_blood = "GO:CC blood microparticle score",
  go_basement = "GO:CC basement membrane score",
  go_myelin = "GO:CC myelin sheath score",
  sv1 = "surrogate variable 1",
  eigengene = "module eigengene",
  jaccard = "best-match Jaccard with the full-data module",
  signed_r2 = "signed scale-free fit R²",
  signed_r2_noise = "the same fit on noise of the same shape",
  mean_k = "mean connectivity",
  inferred_share = "share of mice with no precursor detected for the protein (limpa inferred it)",
  kME = "correlation with the module eigengene"
)

table_sheet <- function(x) {
  as_tibble(x) |>
    house_names() |>
    mutate(across(where(is.list), \(v) map_chr(v, \(m) paste(m, collapse = ";"))))
}

# panels from run_panels(); full, a named list of tables with holds saying what each is.
write_figure_table <- function(panels, name, full = list(), holds = character()) {
  at <- figure_paths(name)
  stopifnot(setequal(names(full), names(holds)))
  with_data <- compact(map(panels, \(x) if (!is.null(x$data)) x))
  sheets <- imap(with_data, \(x, p) {
    if (is.data.frame(x$data)) {
      return(set_names(list(x$data), paste0(at$prefix, p)))
    }
    set_names(x$data, paste0(at$prefix, str_sub(p, 1, 1), "_", names(x$data)))
  }) |>
    unname() |>
    list_flatten()
  sheet_holds <- imap(with_data, \(x, p) {
    if (is.data.frame(x$data)) x$holds else paste0(x$holds, " Table: ", names(x$data), ".")
  }) |>
    unname() |>
    unlist()
  dir.create(dirname(at$data), recursive = TRUE, showWarnings = FALSE)
  saveRDS(list(
    sheets = map(sheets, table_sheet), holds = set_names(sheet_holds, names(sheets)),
    full = map(full, table_sheet), full_holds = holds[names(full)]
  ), at$data)

  saved <- list.files(dirname(at$data), "[.]rds$", full.names = TRUE)
  saved <- map(saved[file.exists(map_chr(
    str_remove(basename(saved), "[.]rds$"), \(n) figure_paths(n)$script
  ))], readRDS)
  sheets <- c(list_flatten(map(saved, "sheets")), list_flatten(map(saved, "full")))
  holds <- c(unlist(map(saved, "holds")), unlist(map(saved, "full_holds")))
  stopifnot(!anyDuplicated(names(sheets)), nchar(names(sheets)) <= 31)
  unknown <- setdiff(unlist(map(sheets, names)), names(COLUMN_MEANINGS))
  if (length(unknown) > 0) stop("no meaning in COLUMN_MEANINGS for: ", toString(unknown))
  index <- tibble(
    sheet = names(sheets), rows = map_int(sheets, nrow), columns = map_int(sheets, ncol),
    holds = unname(holds[names(sheets)]),
    column_meanings = map_chr(sheets, \(x) {
      paste0(names(x), ": ", COLUMN_MEANINGS[names(x)], collapse = "; ")
    })
  )
  writexl::write_xlsx(c(list(index = index), sheets), at$table)
  if (at$kind != "exploratory") to_manuscript(at$table, "Supplementary_Tables")
}
