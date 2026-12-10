# 03_Figures

The paper's figures: one folder per main figure, its one supplementary figure filed with it.

```
Figure_n/
  a_script/Figure_n.R                      the composite: runs panels/ and supp/, saves, writes the table
  a_script/panels/A_<what>.R               one script per panel, named by its letter
  a_script/<what>.R                        code only this figure and its supplement use
  a_script/supp/Supplementary_Figure_n.R   the figure's one multi-page supplement
  a_script/supp/panels/A_<what>.R          its panels, lettered in page order
  b_reports/Figure_n.pdf, .png             sized to their content
  b_reports/supp/Supplementary_Figure_n.pdf, .png   A4 pages, legend at the foot of each; one PNG
                                           per page, _page<k> when there are several
  c_data/Supplementary_Table_n.xlsx        the table behind Figure n and its supplement
  README.md
```

| Folder | Main figure | Supplementary figure | Table |
|---|---|---|---|
| [`Figure_1`](Figure_1/README.md) | Pathways PAS shifts (A) and pathways that track the traits (B) | 1 (11 pages): data quality, what drives the proteome, protein-level results, sensitivity, what adjusting for covariates does, named hypotheses, and every leading-edge protein of the panel A pathways in every mouse | 1 |
| [`Figure_2`](Figure_2/README.md) | Protein complexes in each sex and for treatment × sex (A) and the female and male networks (B, C) | 2 (1 page): every protein of each complex | 2 |

A panel script reads saved step outputs, draws one panel and returns `list(plot, data)`, some also a number its legend needs; it saves nothing. `data` is the table the panel draws, or a named list of tables; a panel whose numbers are already in another sheet returns none. A composite runs its panels with `run_panels()`, letters them with `letter_titles()`, lays them out and saves with `save_figure()`. A main figure's composite then runs its supplement's composite (`run_supplement()`) and writes the table from all their panels with `write_figure_table()`. Where a figure lives follows from its name (`figure_paths()`): `Supplementary_Figure_n` is under `Figure_n/…/supp/`. Code more than one figure uses is in `00_Setup/Shared_functions/figures.R` and `tables.R`.

The style is HRvLR's (`00_Setup/R/theme.R` there), ported to `figures.R`: one type scale (panel titles 10.5 pt, subtitles 7.2, axis and key titles 7, text 6.4, long gene and pathway lists 5.6), the panel letter written into the title-case title and hung left of the panel, block strips in each block's colour, and pathway grids with their row names on the left and their count bars underneath on one scale. Main figures are sized to their content. A supplementary page is A4 with 16 mm margins, the figure in the 178 mm column from the top and its 8 pt legend at the foot; every page of a supplement is drawn at the height left above its tallest legend part.

Legends are written once, the main figures' in [`figure_legends.txt`](figure_legends.txt) and the supplementary figures' in [`supplementary_legends.txt`](supplementary_legends.txt), with the numbers that follow the data as `{placeholders}`. Each composite fills its figure's legend and writes the filled paragraph to the copy in `Manuscript/`. A supplementary page prints its own panels' part at its foot; later pages are headed "Supplementary Figure N, page k."

`Supplementary_Table_n.xlsx`: sheet `index` (each sheet's rows, columns, what it holds and what each column means), then one sheet per panel with data, main figure first, the supplement's sheets prefixed `S_` (`S_A_filtering`; a panel with several tables gives one sheet each, `A_rows`), then the full results behind the figure. Built from step `.rds` files only. What each column means is in `00_Setup/Input/column_meanings.csv`; a column missing from it stops the build. The main figures spell the contrasts out (Female, Male, Treatment × sex); the supplementary panels print codes (F, M, T×S), which the Supplementary Figure 1 legend spells out.

Every run copies the figures, tables and filled legends to [`Manuscript/`](../Manuscript/README.md).

## Run

From the repo root, `Rscript 03_Figures/Figure_1/a_script/Figure_1.R` draws Figure 1, Supplementary Figure 1 and Supplementary Table 1; `run_all.R` runs both main figures. A supplementary composite also runs alone and redraws its figure without touching the table. A panel script runs alone and returns its list without saving.
