# Shared_functions

R code sourced by more than one script, so a contrast, a colour or a table layout is defined once.

| File | Holds | Sourced by |
|---|---|---|
| `helpers.R` | Constants: seed, α, the looser FDR line, the three comparison contrasts, phenotypes, groups and their colours, set-size windows. Paths (`stage_paths()`, `input_path()`, `output_path()`). Quantification: `dpcquant_cached()`, `normalize()`, `protein_elist()`, `run_depth_log2()`, `sv1_removed()`. Gene level: `first_symbol()`, `one_per_gene()`, `gene_ranks()`. Pathway tests: `fgsea_ranked()` and `fgsea_of()`, which marks the distinct sets with `fgsea::collapsePathways`. Small statistics: `pi_score()`, `tier_counts()`, `within_group()`, `partial_r_p()`, `composition_score()`, `jaccard()`. Workbooks: `write_workbook()` | every stage script; figure scripts through `figures.R` |
| `figures.R` | The figure style ported from HRvLR: type scale, `theme_figure()`, `theme_key()`, colours, `block_strips()`, `letter_titles()`. Set names (`short_name()`, `set_label()`). Figure 1's rows (`contrast_rows()`, `trait_rows()`, `confirmed_rows()`, `bold_confirmed()`). Plots more than one panel draws: `dot_grid()`, `contrast_trait_grid()`, `column_count_bars()`, `fibre_column()`, `pca_panel()`, `group_points()`. The leading-edge heatmaps (`heatmap_data()`, `leading_edge_panel()`). Where a figure lives and how it is saved: `figure_paths()`, `run_panels()`, `run_supplements()`, `figure_legend()`, `page_legends()`, `caption_page()`, `save_figure()` | every figure and panel script |
| `tables.R` | `write_figure_table()`: the supplementary and exploratory tables written from the figures' panels (index, one sheet per panel that has data, the full results), and `COLUMN_MEANINGS`, what every column holds | the composites that write a table |

`tests/testthat/test-helpers.R` tests the statistical helpers: `Rscript -e 'testthat::test_dir("tests/testthat")'`.
