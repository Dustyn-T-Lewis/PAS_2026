# The model and the questions asked of it: four group means, one surrogate variable for unwanted
# variation, and five contrasts. 01_Fit reads what this writes and changes neither; the README
# gives the reasons.

source(here::here("00_Setup", "Shared_functions", "helpers.R"))

out <- stage_paths("01_Processing", "03_Design")
inputs <- c(
  proteins = output_path("01_Processing", "02_Quantification", "proteins.rds"),
  filtering = output_path("01_Processing", "01_Filtering", "precursors_filtered.rds")
)
quant <- readRDS(inputs[["proteins"]])
proteins <- quant$proteins
run_qc <- readRDS(inputs[["filtering"]])$run_qc

groups <- model.matrix(~ 0 + group, data = proteins$targets)
colnames(groups) <- sub("^group", "", colnames(groups))
rownames(groups) <- proteins$targets$sample_id

# One surrogate variable (Leek & Storey 2007): the strongest structure left in the normalised full
# proteome once the four group means are removed. The sva vignette estimates the number with
# num.sv() and sets no rule for small studies; its two estimators disagree here (be and leek in
# the workbook), so one is a choice: it costs one of the 16 residual df. The 05_Sensitivity rows
# "run depth instead of sv1" and "no adjustment" check that choice. Its sign is set so it rises
# with run depth.
n_sv <- map_int(c(be = "be", leek = "leek"), \(method) {
  set.seed(SEED)
  sva::num.sv(quant$E_norm$full, groups, method = method)
})
sv1 <- sva::sva(quant$E_norm$full,
  mod = groups, mod0 = matrix(1, ncol(proteins), 1), n.sv = 1
)$sv[, 1]
run_depth <- run_depth_log2(run_qc, colnames(proteins))
sv1 <- sv1 * sign(cor(sv1, run_depth))
design <- cbind(groups, sv1 = sv1)

contrasts <- limma::makeContrasts(
  PAS_vs_VEH_female = PAS_F - VEH_F,
  PAS_vs_VEH_male = PAS_M - VEH_M,
  treatment_by_sex = (PAS_F - VEH_F) - (PAS_M - VEH_M),
  sex_in_VEH = VEH_M - VEH_F,
  sex_in_PAS = PAS_M - PAS_F,
  levels = design
)
surrogate <- tibble(
  sample_id = colnames(proteins), group = proteins$targets$group, sex = proteins$targets$sex,
  sv1 = sv1, run_depth_log2 = run_depth
)
surrogate_r <- tibble(
  mice = c("all", unname(SEX_NAMES)),
  r_with_run_depth = c(
    cor(sv1, run_depth),
    map_dbl(names(SEX_NAMES), \(s) cor(sv1[surrogate$sex == s], run_depth[surrogate$sex == s]))
  ),
  treatment_p = c(NA, map_dbl(names(SEX_NAMES), \(s) {
    keep <- surrogate$sex == s
    t.test(sv1[keep] ~ proteins$targets$treatment[keep])$p.value
  }))
)
plot_index <- preview_pdf(file.path(out$reports, "03_design.pdf"), list(
  "surrogate variable against run depth" = \() {
    plot(run_depth, sv1,
      pch = SEX_SHAPES[surrogate$sex], col = GROUP_COLOURS[surrogate$group],
      xlab = "Run depth (log2 precursors identified)", ylab = "Surrogate variable 1",
      main = sprintf("r = %.2f", surrogate_r$r_with_run_depth[1])
    )
    legend("topleft", FIGURE_GROUPS,
      col = GROUP_COLOURS[FIGURE_GROUPS], pch = SEX_SHAPES[str_sub(FIGURE_GROUPS, -1)], bty = "n"
    )
  }
))

saveRDS(
  list(design = design, contrasts = contrasts, surrogate = surrogate, surrogate_r = surrogate_r),
  file.path(out$data, "design.rds")
)

write_workbook(
  list(
    design = as_tibble(design, rownames = "sample_id"),
    contrasts = as_tibble(contrasts, rownames = "group"),
    comparisons = tibble(contrast = CONTRASTS, comparison = coalesce(
      names(COMPARISON_CONTRASTS)[match(CONTRASTS, COMPARISON_CONTRASTS)], "context"
    )),
    surrogate = mutate(surrogate, sex = SEX_NAMES[sex]), surrogate_r = surrogate_r,
    n_sv = tibble(method = names(n_sv), n_sv = n_sv, used = 1L), plot_index = plot_index
  ),
  c(
    "Design matrix, one row per mouse: four group means and the surrogate variable sv1.",
    "Contrast matrix: the five questions as group weights.",
    "Which comparison reads each contrast; the baseline sex contrasts are context only.",
    "Surrogate variable and run depth per mouse.",
    "Surrogate variable's r with run depth, overall and within sex; Welch p for PAS v vehicle.",
    "Surrogate variables sva::num.sv() estimates with each method, and the number used.",
    "Which PDF page shows what."
  ),
  out$workbook
)

contrasts
surrogate_r
n_sv
