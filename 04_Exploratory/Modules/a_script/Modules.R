# Modules, exploratory and not part of the manuscript: co-abundance modules (WGCNA), on two A4
# pages, tests, eigengenes and stability (A-C) then construction checks and content (D-F), each page
# with its part of the legend (04_Exploratory/exploratory_legends.txt), and Modules_Table.xlsx with
# the membership and every module test.
source(here::here("00_Setup", "Shared_functions", "figures.R"))
source(here::here("00_Setup", "Shared_functions", "tables.R"))

panels <- run_panels("Modules")
plots <- letter_titles(map(panels, "plot"))
modules <- readRDS(output_path("01_Processing", "06_Modules", "modules.rds"))
fit <- readRDS(output_path("02_Statistics", "01_Fit", "fit.rds"))
targets <- readRDS(
  output_path("01_Processing", "02_Quantification", "proteins.rds")
)$proteins$targets
# B's y title kept by its own axis, not aligned with A's long row names.
eigengenes <- free(plots$B_eigengenes, type = "label", side = "l")
# Keys under each panel, so the panels keep the column width.
pages <- list(
  plots$A_module_tests / (eigengenes | plots$C_stability + plot_layout(widths = c(2, 1))) +
    plot_layout(heights = c(1.2, 1)),
  (plots$D_soft_power | plots$E_nuisance) / plots$F_content + plot_layout(heights = c(1, 1.6))
) |>
  map(\(page) page & theme(legend.position = "bottom"))
tests <- bind_rows(fit$module_contrasts, fit$module_associations)
reached <- with(modules$soft, power[signed_r2 >= modules$settings$rsq_cut])
power_reason <- if (length(reached) > 0) {
  paste0(
    "the first at which the fit reaches ", modules$settings$rsq_cut,
    if (modules$settings$power == modules$settings$faq_power) {
      ", also the WGCNA FAQ value for 20 to 30 samples"
    }
  )
} else {
  paste("no power reaches", modules$settings$rsq_cut, "so the WGCNA FAQ value for 20 to 30 samples")
}
legend <- page_legends("Modules", "\\(D\\)", values = list(
  wgcna = modules$settings$wgcna, min_size = modules$settings$min_size,
  merge = 1 - modules$settings$merge,
  proteins = format(nrow(modules$membership), big.mark = ","), modules = length(modules$modules),
  never = sum(modules$stability$reform_share == 0), reform = modules$settings$reform,
  n_draws = modules$settings$n_draws, draw_size = modules$settings$per_group,
  per_group = max(table(targets$group)), mice = nrow(targets), power = modules$settings$power,
  power_reason = power_reason, min_fdr = sprintf("%.2f", min(tests$fdr)),
  contrast_df = fit$module_contrasts$df[1], trait_df = fit$module_associations$df[1],
  alpha = ALPHA, pages = length(pages)
))
save_figure(pages, "Modules", 178, page_height(legend), legend)
write_figure_table(list(Modules = panels),
  full = list(
    membership = modules$membership, module_contrasts = fit$module_contrasts,
    module_associations = fit$module_associations
  ),
  holds = c(
    membership = "Every protein's module and membership (06_Modules).",
    module_contrasts = "Every eigengene in every contrast (01_Fit).",
    module_associations = "Every eigengene at every trait within each sex (01_Fit)."
  )
)
