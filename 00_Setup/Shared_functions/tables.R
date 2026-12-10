# The table behind each figure, HRvLR's way: c_data/Supplementary_Table_<n>.xlsx for a main figure
# and its supplements, written by the main figure's script, and <name>_Table.xlsx for an
# exploratory folder: index, then one sheet per drawn panel, main then supplements (A_rows,
# S1_B_phenotype_pca; a panel whose data is a list of tables gives one sheet per table), then the
# full results. A panel with no data gives no sheet. Sourced, after figures.R, by the composites
# that write a table.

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
  module = "co-abundance module (WGCNA colour), or network module (sex letter and number)",
  folded_into = "the stronger complex this one shares half its members with (itself if kept)",
  pellets = "pellets of that sex, of ten, in which the protein was detected",
  complex = "the complex, as Supplementary Figure 5 names it",
  page = "page of Supplementary Figure 4 that draws the protein",
  name = "the module's name in Figure 2, its strongest GO:BP set",
  seen_in_males = "share of the complex's members detected in 3 or more of the ten male pellets",
  module_genes = "the module's proteins",
  module_size = "proteins in the module",
  in_module = "module proteins in the set",
  top = "the module's strongest set, which names it in Figure 2",
  from = "one protein of a STRING physical link",
  to = "the other protein of the link",
  score = "STRING combined score of the physical link (0 to 1000)",
  proteins_tested = "which proteins at p ≤ 0.05 were tested: all, higher or lower with PAS",
  proteins = "proteins tested that STRING maps",
  links = "physical links among them",
  links_expected = "mean links among degree-matched draws",
  ratio = "links over links expected",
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
  figure = "the Figure 1 panel whose row this is",
  key = "contrast or trait (sex: phenotype) that chose the row",
  full_name = "the name the full-results sheets use for the code",
  # Rows and layout of the grids
  block = "figure block the row sits in",
  chosen_in = "contrast or trait that chose the row",
  column = "grid column",
  column_block = "block of grid columns: contrasts, female traits or male traits",
  section = "block of grid columns: contrasts or traits",
  shown = "TRUE where the set represents its overlap group in that test",
  selected = "TRUE in the cell that chose the row",
  in_figure_2 = "TRUE where Figure 2 draws it",
  in_supp_4 = "TRUE where Supplementary Figure 4 draws the protein",
  families = "GO Slim families the set falls in",
  what = "row kind: mouse score, trait loading or envfit arrow",
  kind = "kind of code",
  code = "code the figures print",
  meaning = "what the code stands for",
  unit = "unit",
  step = "filtering step",
  comparison = "PAS vs VEH within a sex, or T×S (female PAS effect against the male)",
  test = "test reported in the row",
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
  effect = "log2 fold change (contrast) or slope per SD of the trait (association) at key",
  estimate = paste(
    "eigengene difference at the contrast (difference of differences for T×S), or slope of the",
    "protein (log2), eigengene or set score per SD of the trait (SD over all mice) within one sex"
  ),
  ci_low = "lower 95% confidence limit",
  ci_high = "upper 95% confidence limit",
  abundance = "mean across mice: log2 abundance (protein) or singscore (scored set)",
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
  pi_score = "Π, p raised to |log2 FC|; a ranking, controls no error rate",
  pi_score_female = "Π in females",
  pi_score_male = "Π in males",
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
  fibre_r = "Pearson r with the contractile muscle fibre score, group means removed from both",
  fibre_p = "p of fibre_r",
  distinct_fdr_le_0.05 = "distinct sets at FDR ≤ 0.05 (one per overlap group)",
  all_fdr_le_0.05 = "all sets at FDR ≤ 0.05",
  overlap = "set members in the module",
  # Counts and values
  n = "count",
  n_pas = "PAS mice",
  n_veh = "vehicle mice",
  tests = "proteins tested",
  chance = "value expected by chance",
  top_shared = "of the baseline's smallest-p proteins, how many stay in the variant's",
  value = "phenotype value as measured",
  pct_change = "PAS effect, % change against the same sex's vehicle; for T×S, female against male",
  pct_mito_signal = "% of protein signal from MitoCarta proteins",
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
    mutate(across(where(is.list), collapse_members))
}

# panels: run_panels() output per figure, named by figure, main first; full: named tables with
# holds saying what each is. A panel's several tables share its description, given in full on the
# first sheet and by reference on the rest.
write_figure_table <- function(panels, full = list(), holds = character()) {
  sheets <- imap(panels, \(figure, name) {
    prefix <- figure_paths(name)$prefix
    imap(compact(map(figure, "data")), \(d, p) {
      if (is.data.frame(d)) {
        return(list(list(sheet = paste0(prefix, p), data = d, holds = figure[[p]]$holds)))
      }
      first <- paste0(prefix, str_sub(p, 1, 1), "_", names(d)[1])
      imap(d, \(x, k) {
        sheet <- paste0(prefix, str_sub(p, 1, 1), "_", k)
        list(
          sheet = sheet, data = x,
          holds = if (sheet == first) {
            paste0(figure[[p]]$holds, " This sheet: ", k, ".")
          } else {
            paste0("Same panel as ", first, "; this sheet: ", k, ".")
          }
        )
      })
    })
  }) |>
    list_flatten() |>
    list_flatten() |>
    c(imap(full, \(x, k) list(sheet = k, data = x, holds = holds[[k]])))
  names(sheets) <- map_chr(sheets, "sheet")
  stopifnot(!anyDuplicated(names(sheets)), nchar(names(sheets)) <= 31)
  tables <- map(sheets, \(x) table_sheet(x$data))
  unknown <- setdiff(unlist(map(tables, names)), names(COLUMN_MEANINGS))
  if (length(unknown) > 0) stop("no meaning in COLUMN_MEANINGS for: ", toString(unknown))
  index <- tibble(
    sheet = names(tables), rows = map_int(tables, nrow), columns = map_int(tables, ncol),
    holds = map_chr(sheets, "holds"),
    column_meanings = map_chr(tables, \(x) {
      paste0(names(x), ": ", COLUMN_MEANINGS[names(x)], collapse = "; ")
    })
  )
  at <- figure_paths(names(panels)[1])
  dir.create(dirname(at$table), showWarnings = FALSE)
  writexl::write_xlsx(c(list(index = index), tables), at$table)
  if (at$kind != "exploratory") to_manuscript(at$table, "Supplementary_Tables")
}
