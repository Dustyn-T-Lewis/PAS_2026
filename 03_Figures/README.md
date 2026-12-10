# 03_Figures

The paper's figures, laid out as in HRvLR: one folder per main figure, its supplementary figures filed with it.

```
Figure_n/
  a_script/Figure_n.R                      the composite: runs panels/ and supp/, saves, writes the table
  a_script/panels/A_<what>.R               one script per panel, named by its letter
  a_script/supp/Supplementary_Figure_m.R   a supplementary figure filed with Figure n
  a_script/supp/panels/Sm_A_<what>.R       its panels
  b_reports/Figure_n.pdf, .png             180 to 240 mm wide, sized to their content
  b_reports/supp/Supplementary_Figure_m.pdf, .png   A4 pages, legend at the foot of each; one PNG
                                           per page, _page<k> when there are several
  c_data/Supplementary_Table_n.xlsx        the table behind Figure n and its supplements
  README.md
```

| Folder | Main figure | Supplementary figures | Table |
|---|---|---|---|
| [`Figure_1`](Figure_1/README.md) | Pathways PAS shifts (A) and pathways that track the traits (B) | 1, study, data and model; 2, proteins, sensitivity and named hypotheses; 3, the full trait grid | 1 |
| [`Figure_2`](Figure_2/README.md) | Proteins behind the pathway calls, at the group level | 4, the same proteins mouse by mouse, for every Figure 1 row | 2 |
| [`Figure_3`](Figure_3/README.md) | Protein complexes (A), the proteins of those that pass FDR (B) and the female and male networks (C, D) | none | 3 |

A panel script reads saved step outputs, draws one panel and returns `list(plot, data)`, some also its size or its parts; it saves nothing. `data` is the table the panel draws, or a named list of tables; a panel whose numbers are already in another sheet returns none. A composite runs its panels with `run_panels()`, letters them with `letter_titles()`, lays them out and saves with `save_figure()`. A main figure's composite then runs its supplements' composites (`run_supplements()`) and writes the table from all their panels with `write_figure_table()`. Shared figure code is in `00_Setup/Shared_functions/figures.R` and `tables.R`.

The style is HRvLR's (`00_Setup/R/theme.R` there), ported to `figures.R`: one type scale (panel titles 10.5 pt, subtitles 7.2, axis and key titles 7, text 6.4, long gene and pathway lists 5.6), the panel letter written into the title-case title and hung left of the panel, block strips in each block's colour, and pathway grids with their row names on the left and their count bars underneath on one scale. Main figures are 180 to 240 mm wide, sized to their content. A supplementary page is A4 with 16 mm margins, the figure in the 178 mm column from the top and its 8 pt legend at the foot; a figure taller than the space above the legend gets a proportionally larger page instead of being drawn smaller.

Legends are written once, the main figures' in [`figure_legends.txt`](figure_legends.txt) and the supplementary figures' in [`supplementary_legends.txt`](supplementary_legends.txt), with the numbers that follow the data as `{placeholders}`. Each composite fills its figure's legend and writes the filled paragraph to the copy in `Manuscript/`. A supplementary page prints its own panels' part at its foot; later pages are headed "Supplementary Figure N, page k."

`Supplementary_Table_n.xlsx`: sheet `index` (each sheet's rows, columns, what it holds and what each column means), then one sheet per panel with data, main figure first (`S1_C_phenotype_effects`; a panel with several tables gives one sheet each, `S1_B_points`), then the full results behind the figure. Built from step `.rds` files only. The main figures spell the contrasts out (Female, Male, Treatment × sex); the supplementary panels print codes (F, M, T×S, CSA), and Supplementary Table 1's `S1_E_codes` gives the name each code has in the full-results sheets.

Every run copies the figures, tables and filled legends to [`Manuscript/`](../Manuscript/README.md).

## Run

From the repo root, `Rscript 03_Figures/Figure_1/a_script/Figure_1.R` draws Figure 1, Supplementary Figures 1 to 3 and Supplementary Table 1; `run_all.R` runs both main figures. A supplementary composite also runs alone and redraws its figure without touching the table. A panel script runs alone and returns its list without saving.
