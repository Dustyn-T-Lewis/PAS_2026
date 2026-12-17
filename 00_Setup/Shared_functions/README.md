# Shared_functions

R code that more than one script sources. A contrast, a colour or a table layout is defined here once.

| File | Holds | Sourced by |
|---|---|---|
| `helpers.R` | Constants: seed, α, the looser FDR line, the DIA-NN q-value cutoff, the three comparison contrasts, phenotypes, groups and their colours, set-size windows and detection minimums. Paths: `input_path()`, `output_path()`, `stage_paths()`, `open_report()`. Quantification: `dpcquant_cached()`, `normalise_columns()`, `protein_elist()`. Protein fit: `fit_contrast()`. Gene level: `first_symbol()`, `one_per_gene()`, `gene_ranks()`. Gene sets: `fgsea_of()`, which runs fgsea and marks the sets `fgsea::collapsePathways` keeps, `fold_overlapping()`, `collection_of()`, `collapse_members()`. Small statistics: `pi_score()`, `within_group()`, `partial_r_p()`, `composition_score()`. Workbooks: `house_names()`, `write_workbook()` | every stage script; figure scripts through `figures.R` |
| `figures.R` | The style: type scale, `theme_figure()`, colours, `block_strips()`, `letter_titles()`. Set names: `short_name()`, `set_label()`. Shared plots: `dot_grid()`, `contrast_grid()`, `group_points()`. Where a figure lives and how it is saved: `figure_paths()`, `run_panels()`, `run_supplement()`, `figure_legend()`, `page_legends()`, `page_height()`, `save_figure()`. Code that one figure owns sits beside it: `03_Figures/Figure_1/a_script/pathway_rows.R` and `03_Figures/Figure_2/a_script/network_plot.R` | every figure and panel script |
| `tables.R` | `write_figure_table()`: the supplementary and exploratory tables written from the figures' panels (one sheet per panel that has data, then the full results) | the composite scripts that write a table |
