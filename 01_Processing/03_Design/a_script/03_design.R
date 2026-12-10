# The model and the questions asked of it: four group means, one surrogate variable for unwanted
# variation, and three contrasts. 01_Fit reads what this writes and changes neither; the README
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
grDevices::cairo_pdf(file.path(out$reports, "03_design.pdf"), width = 7, height = 5, onefile = TRUE)

groups <- model.matrix(~ 0 + group, data = proteins$targets)
colnames(groups) <- sub("^group", "", colnames(groups))
rownames(groups) <- proteins$targets$sample_id

# One surrogate variable (Leek & Storey 2007): the strongest structure left in the normalised full
# proteome once the four group means are removed. The sva vignette estimates the number with
# num.sv() and sets no rule for small studies, so one is a choice: it costs one of the 16 residual
# df. The 05_Sensitivity rows "run depth instead of sv1" and "no adjustment" check that choice.
# Its sign is set so it rises with run depth.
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
  levels = design
)
surrogate <- tibble(
  sample_id = colnames(proteins), group = proteins$targets$group, sex = proteins$targets$sex,
  sv1 = sv1, run_depth_log2 = run_depth
)
# sv1 must not carry the treatment effect it is fitted beside: Welch t, PAS against VEH, per sex.
treatment_p <- map_dbl(set_names(names(SEX_NAMES), SEX_NAMES), \(s) {
  keep <- surrogate$sex == s
  t.test(sv1[keep] ~ proteins$targets$treatment[keep])$p.value
})
plot(run_depth, sv1,
  pch = SEX_SHAPES[surrogate$sex], col = GROUP_COLOURS[surrogate$group],
  xlab = "Run depth (log2 precursors identified)", ylab = "Surrogate variable 1",
  main = sprintf("r = %.2f", cor(sv1, run_depth))
)
legend("topleft", FIGURE_GROUPS,
  col = GROUP_COLOURS[FIGURE_GROUPS], pch = SEX_SHAPES[str_sub(FIGURE_GROUPS, -1)], bty = "n"
)
invisible(dev.off())

saveRDS(
  list(design = design, contrasts = contrasts, surrogate = surrogate),
  file.path(out$data, "design.rds")
)

write_workbook(
  list(
    design = as_tibble(design, rownames = "sample_id"),
    contrasts = as_tibble(contrasts, rownames = "group"),
    surrogate = mutate(surrogate, sex = SEX_NAMES[sex]),
    treatment_test = tibble(sex = names(treatment_p), treatment_p)
  ),
  c(
    "Design matrix, one row per mouse: four group means and the surrogate variable sv1.",
    "Contrast matrix: the three questions as group weights.",
    "Surrogate variable and run depth per mouse.",
    "Welch p for PAS against vehicle on the surrogate variable, within each sex."
  ),
  out$workbook
)
