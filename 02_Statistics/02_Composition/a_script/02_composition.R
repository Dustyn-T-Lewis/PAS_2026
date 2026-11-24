# What went into each pellet. A mitochondria-enriched pellet also carries contractile,
# sarcoplasmic reticulum, blood, basement membrane and nerve material in varying amounts, and a
# PAS effect on any of those could pass for a change in the tissue. Each mouse gets a score per
# GO:CC set (composition_score()). Three shares of signal sit beside them: MitoCarta (from
# 02_Quantification), contractile (the GO:CC contractile set, computed the same way) and
# haemoglobin, which is filtered out of the proteome as a contaminant and so read from DIA-NN's
# normalised precursor signal with the q-value filters 01_Filtering applies. Each measure is tested
# for PAS within each sex (Welch t), with the difference and its 95% CI.

source(here::here("00_Setup", "Shared_functions", "helpers.R"))

MEASURES <- c(
  mito_share = "MitoCarta share (% of signal)",
  contractile_share = "Contractile share (% of signal)",
  hb = "Haemoglobin share (% of signal)",
  go_muscle_fiber = "Contractile muscle fibre", go_sr_membrane = "SR membrane",
  go_blood = "Blood microparticle", go_basement = "Basement membrane", go_myelin = "Myelin sheath"
)

out <- stage_paths("02_Statistics", "02_Composition")
inputs <- c(
  proteins = output_path("01_Processing", "02_Quantification", "proteins.rds"),
  gene_sets = output_path("01_Processing", "04_Gene_Sets", "gene_sets.rds"),
  report = input_path("report.parquet")
)
quant <- readRDS(inputs[["proteins"]])
gs <- readRDS(inputs[["gene_sets"]])
targets <- as_tibble(quant$proteins$targets)

scored <- map(gs$composition, \(symbols) composition_score(quant, symbols))
members <- imap(scored, \(s, measure) {
  tibble(
    measure = measure, protein = s$proteins,
    gene = first_symbol(quant$proteins$genes[s$proteins, "Genes"])
  )
}) |>
  list_rbind()

signal_share <- \(keep, E) 100 * colSums(2^E[keep, ]) / colSums(2^E)
contractile <- map_lgl(
  str_split(quant$proteins$genes$Genes, ";"), \(g) any(g %in% gs$composition$go_muscle_fiber)
)

report <- nanoparquet::read_parquet(inputs[["report"]],
  col_select = c("Run", "Genes", "Precursor.Normalised", "Q.Value", "Lib.Q.Value", "Lib.PG.Q.Value")
) |>
  filter(
    Q.Value <= Q_CUTOFF, Lib.Q.Value <= Q_CUTOFF, Lib.PG.Q.Value <= Q_CUTOFF, Run %in% targets$run
  )
haemoglobin <- report |>
  summarise(
    hb = 100 * sum(Precursor.Normalised[str_detect(Genes, "^Hb[ab]")]) /
      sum(Precursor.Normalised),
    .by = Run
  )

pellet <- targets |>
  select(sample_id, run, sex, treatment, group) |>
  mutate(
    mito_share = unname(quant$pct_mito[sample_id]),
    contractile_share = unname(signal_share(contractile, quant$proteins$E)[sample_id]),
    hb = haemoglobin$hb[match(run, haemoglobin$Run)],
    !!!map(scored, \(s) unname(s$score[targets$sample_id]))
  ) |>
  select(-run)
stopifnot(!anyNA(pellet))

tests <- pellet |>
  pivot_longer(all_of(names(MEASURES)), names_to = "measure", values_to = "score") |>
  reframe(
    {
      w <- t.test(score[treatment == "PAS"], score[treatment == "VEH"])
      tibble(
        mean_pas = mean(score[treatment == "PAS"]), mean_veh = mean(score[treatment == "VEH"]),
        difference = unname(w$estimate[1] - w$estimate[2]),
        ci_low = w$conf.int[1], ci_high = w$conf.int[2], p = w$p.value
      )
    },
    .by = c(measure, sex)
  ) |>
  mutate(sex = unname(SEX_NAMES[sex]), label = MEASURES[measure], .after = measure)

plot_index <- preview_pdf(file.path(out$reports, "02_composition.pdf"), list(
  "composition measures by group" = \() {
    par(mfrow = c(2, 4), mar = c(5, 4, 3, 1))
    iwalk(MEASURES, \(label, measure) {
      group <- factor(pellet$group, FIGURE_GROUPS)
      boxplot(pellet[[measure]] ~ group,
        las = 2, xlab = "", ylab = "", main = label, cex.main = 0.8
      )
      stripchart(pellet[[measure]] ~ group, vertical = TRUE, add = TRUE, pch = 16)
    })
  }
))

saveRDS(
  list(pellet = pellet, tests = tests, members = members, measures = MEASURES),
  file.path(out$data, "composition.rds")
)
write_workbook(
  list(
    tests = tests, pellet = mutate(pellet, sex = SEX_NAMES[sex]),
    members = members, plot_index = plot_index
  ),
  c(
    "Per measure and sex: PAS and vehicle means, difference with 95% CI, Welch p.",
    paste(
      "Per mouse: MitoCarta, contractile and haemoglobin share of signal (%), and each GO:CC",
      "score (mean scaled log2 abundance)."
    ),
    str_glue("Proteins scored per GO:CC set (detected in at least {MIN_MICE_DETECTED} mice)."),
    "Which PDF page shows what."
  ),
  out$workbook
)

count(members, measure, name = "proteins")
tests
