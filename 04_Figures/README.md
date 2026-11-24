# 04_Figures

One script per panel. Each script reads saved step outputs, draws one panel and returns `list(plot, data)`; some also return `height_mm`. A panel whose table is already a sheet of the step that computed it returns `source`, naming that sheet, in place of `data`. Nothing here saves a file. The scripts in [`05_Manuscript/a_script`](../05_Manuscript/README.md) run these panels with `run_panels()`, lay them out and write the PDFs, PNGs and workbooks.

Code that more than one panel uses is in `00_Setup/Shared_functions/figures.R`: the pathway grid with its fibre r and model B/C columns, the count bars and the keys beside them (`grid_with_bars()`), the Figure 1, 2 and 3 row selection (`contrast_rows()`, `trait_rows()`, `figure_3_rows()`), the leading-edge heatmap, the PCA panel, the set-name cleaning (`set_label()`) and the codes every figure prints for groups, contrasts and traits (spelt out in Supplementary Figure 1E).

A supplementary figure's panel files start with their letter, which runs on across its pages (A to Q in Supplementary Figure 1); `run_panels()` tags each plot with it in upper case.

| Folder | Panels | Reads |
|---|---|---|
| `Figure_1` | `a_pathways` | 03_Enrichment, 05_Sensitivity |
| `Figure_2` | `a_trait_pathways` | 03_Enrichment, 05_Sensitivity |
| `Figure_3` | `a_leading_edge` | 01_Fit, 02_Composition, 03_Enrichment, 05_Sensitivity, 02_Quantification |
| `Supplementary_Figure_1` | `a_design`, `b_phenotype_pca`, `c_phenotype_effects`, `d_phenotype_values`, `e_codes`; `f_filtering`, `g_run_depth`, `h_normalisation`, `i_mito_share`; `j_pca_before`, `k_pca_after`, `l_permanova`, `m_covariate_rho`, `n_pellet`; `o_component_r2`, `p_protein_counts`, `q_volcanoes` | `assets/design.png`, 01_Filtering, 02_Quantification, 03_Design, 01_Fit, 02_Composition, 04_PCA |
| `Supplementary_Figure_2` | `a_top_proteins`, `b_female_vs_male`; `c_model_counts`, `d_model_rows`; `e_variant_counts`, `f_variant_proteins`; `g_compartments`, `h_literature` | 01_Fit, 03_Enrichment, 05_Sensitivity |
| `Supplementary_Figure_3` | `a_trait_pathways` | 03_Enrichment |
| `Supplementary_Figure_4` | `a_leading_edge` (one plot per page) | as Figure 3 |
| `Supplementary_Figure_5` | `a_complexes` | 01_Fit |
| `Supplementary_Figure_6` | `a_module_tests`, `b_eigengenes`, `c_stability`; `d_soft_power`, `e_nuisance`, `f_content` | 06_Modules, 01_Fit |

Semicolons separate the panels of one page from the next. `Supplementary_Figure_1/assets/design.png` is an image, not a plot; `Supplementary_Figure_1/assets/design_spec/` holds the spec it was drawn from.

## Run

A panel runs alone from the repo root, for example `Rscript 04_Figures/Supplementary_Figure_1/f_filtering.R`, and returns its list without saving. To get the figure, run its script in `05_Manuscript/a_script/`.
