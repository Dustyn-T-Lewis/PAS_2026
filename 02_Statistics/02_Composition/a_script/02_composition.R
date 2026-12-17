# What went into each pellet. A mitochondria-enriched pellet also carries contractile,
# sarcoplasmic reticulum, blood, basement membrane and nerve material in varying amounts, and a
# PAS effect on any of those could pass for a change in the tissue. Each mouse gets a score per
# GO:CC set (composition_score()). Beside them sit the MitoCarta share of signal (from
# 02_Quantification), the contractile share (the GO:CC contractile set, computed the same way) and
# the haemoglobin index (01_Filtering). Each measure is tested for PAS within each sex (Welch t),
# with the difference and its 95% CI.

source(here::here("00_Setup", "Shared_functions", "helpers.R"))

MEASURES <- c(
  mito_share = "MitoCarta share (% of signal)",
  contractile_share = "Contractile share (% of signal)",
  hb = "Haemoglobin index (log2 share, centred)",
  go_muscle_fiber = "Contractile muscle fibre", go_sr_membrane = "SR membrane",
  go_blood = "Blood microparticle", go_basement = "Basement membrane", go_myelin = "Myelin sheath"
)

out <- stage_paths("02_Statistics", "02_Composition")
quant <- readRDS(output_path("01_Processing", "02_Quantification", "proteins.rds"))
filtered <- readRDS(output_path("01_Processing", "01_Filtering", "precursors_filtered.rds"))
gene_sets <- readRDS(output_path("01_Processing", "04_Gene_Sets", "gene_sets.rds"))
targets <- as_tibble(quant$proteins$targets)

scored <- map(gene_sets$composition, \(symbols) composition_score(quant, symbols))
members <- imap(scored, \(s, measure) {
  tibble(
    measure = measure, protein = s$proteins,
    gene = first_symbol(quant$proteins$genes[s$proteins, "Genes"])
  )
}) |>
  list_rbind()

signal_share <- \(keep, E) 100 * colSums(2^E[keep, ]) / colSums(2^E)
contractile <- map_lgl(
  str_split(quant$proteins$genes$Genes, ";"), \(g) any(g %in% gene_sets$composition$go_muscle_fiber)
)

pellet <- targets |>
  select(sample_id, sex, treatment, group) |>
  mutate(
    mito_share = unname(quant$pct_mito[sample_id]),
    contractile_share = unname(signal_share(contractile, quant$proteins$E)[sample_id]),
    hb = unname(filtered$hb_index[sample_id]),
    !!!map(scored, \(s) unname(s$score[targets$sample_id]))
  )

tests <- pellet |>
  pivot_longer(all_of(names(MEASURES)), names_to = "measure", values_to = "score") |>
  reframe(
    broom::tidy(t.test(score[treatment == "PAS"], score[treatment == "VEH"])) |>
      transmute(
        mean_pas = estimate1, mean_veh = estimate2, difference = estimate, ci_low = conf.low,
        ci_high = conf.high, p = p.value
      ),
    .by = c(measure, sex)
  ) |>
  mutate(sex = unname(SEX_NAMES[sex]), label = MEASURES[measure], .after = measure)

open_report(out)
par(mfrow = c(2, 4), mar = c(5, 4, 3, 1))
iwalk(MEASURES, \(label, measure) {
  group <- factor(pellet$group, FIGURE_GROUPS)
  boxplot(pellet[[measure]] ~ group, las = 2, xlab = "", ylab = "", main = label, cex.main = 0.8)
  stripchart(pellet[[measure]] ~ group, vertical = TRUE, add = TRUE, pch = 16)
})
invisible(dev.off())

saveRDS(
  list(pellet = pellet, tests = tests, members = members, measures = MEASURES),
  file.path(out$data, "composition.rds")
)
write_workbook(
  list(tests = tests, pellet = mutate(pellet, sex = SEX_NAMES[sex]), members = members),
  c(
    "Per measure and sex: PAS and vehicle means, difference with 95% CI, Welch p.",
    paste(
      "Per mouse: MitoCarta and contractile share of signal (%), haemoglobin index, and each",
      "GO:CC score (mean scaled log2 abundance)."
    ),
    str_glue("Proteins scored per GO:CC set (detected in at least {MIN_MICE_DETECTED} mice).")
  ),
  out$workbook
)
