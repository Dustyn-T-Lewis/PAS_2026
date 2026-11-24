# Supplementary Figure 6, exploratory: co-abundance modules (WGCNA), on two A4 pages, tests,
# eigengenes and stability (A-C) then construction checks and content (D-F), each page with its
# part of the legend (05_Manuscript/supplementary_legends.txt); one workbook.
source(here::here("00_Setup", "Shared_functions", "helpers.R"))

panels <- run_panels("Supplementary_Figure_6", c(
  "a_module_tests", "b_eigengenes", "c_stability", "d_soft_power", "e_nuisance", "f_content"
))
p <- map(panels, "plot")
m <- readRDS(output_path("01_Processing", "06_Modules", "modules.rds"))
fit <- readRDS(output_path("02_Statistics", "01_Fit", "fit.rds"))
# B's y title kept by its own axis, not aligned with A's long row names.
eigengenes <- free(p$b_eigengenes, type = "label", side = "l")
pages <- list(
  p$a_module_tests / (eigengenes | p$c_stability + plot_layout(widths = c(2, 1))) +
    plot_layout(heights = c(1.2, 1)),
  (p$d_soft_power | p$e_nuisance) / p$f_content + plot_layout(heights = c(1, 1.6))
)
tests <- bind_rows(fit$module_contrasts, fit$module_associations)
reached <- with(m$soft, power[signed_r2 >= m$settings$rsq_cut])
power_reason <- if (length(reached) > 0) {
  paste0(
    "the first at which the fit reaches ", m$settings$rsq_cut,
    if (m$settings$power == m$settings$faq_power) ", also the WGCNA FAQ value for 20 to 30 samples"
  )
} else {
  paste("no power reaches", m$settings$rsq_cut, "so the WGCNA FAQ value for 20 to 30 samples")
}
legends <- page_legends("Supplementary_Figure_6", "D", values = list(
  wgcna = m$settings$wgcna, min_size = m$settings$min_size, merge = 1 - m$settings$merge,
  proteins = format(nrow(m$membership), big.mark = ","), modules = length(m$modules),
  never = sum(m$stability$reform_share == 0), reform = m$settings$reform,
  n_draws = m$settings$n_draws, draw_size = m$settings$per_group,
  per_group = max(table(fit$targets$group)), mice = nrow(fit$targets), power = m$settings$power,
  power_reason = power_reason, min_fdr = sprintf("%.2f", min(tests$fdr)),
  contrast_df = fit$module_contrasts$df[1], trait_df = fit$module_associations$df[1],
  alpha = ALPHA
))
save_supplement(pages, legends, "Supplementary_Figure_6")
write_figure_workbook(panels, "Supplementary_Figure_6")
