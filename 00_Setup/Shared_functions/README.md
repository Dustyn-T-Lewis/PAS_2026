# Shared_functions

R code sourced by more than one script, so a contrast, a colour or a table layout is defined once.

| File | Holds | Sourced by |
|---|---|---|
| `helpers.R` | Constants: seed, α, the looser FDR line, the three comparison contrasts, phenotypes, groups and their colours, set-size windows. Paths (`stage_paths()`, `input_path()`, `output_path()`). Quantification: `dpcquant_cached()`, `normalize()`, `protein_elist()`, `run_depth_log2()`, `sv1_removed()`. Gene level: `first_symbol()`, `one_per_gene()`, `gene_ranks()`. Pathway tests: `fgsea_ranked()` and `fgsea_of()`, which marks the distinct sets with `fgsea::collapsePathways`. Small statistics: `pi_score()`, `tier_counts()`, `within_group()`, `partial_r_p()`, `composition_score()`, `jaccard()`. Workbooks: `write_workbook()` | every stage script; figure scripts through `figures.R` |
| `figures.R` | What more than one figure uses. The style: type scale, `theme_figure()`, `theme_key()`, colours, `block_strips()`, `letter_titles()`. Set names (`short_name()`, `set_label()`). Shared plots: `dot_grid()`, `group_points()`. Where a figure lives and how it is saved: `figure_paths()`, `run_panels()`, `run_supplement()`, `figure_legend()`, `page_legends()`, `page_height()`, `save_figure()`. Code one figure owns sits beside it: `03_Figures/Figure_1/a_script/pathway_rows.R`, `03_Figures/Figure_2/a_script/network_plot.R` | every figure and panel script |
| `tables.R` | `write_figure_table()`: the supplementary and exploratory tables written from the figures' panels (index, one sheet per panel that has data, the full results), and `COLUMN_MEANINGS`, what every column holds, read from `00_Setup/Input/column_meanings.csv` | the composites that write a table |

`tests/testthat/test-helpers.R` tests the statistical helpers: `Rscript -e 'testthat::test_dir("tests/testthat")'`.
