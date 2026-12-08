# Figure 2

The proteins behind the main pathway calls, per mouse.

| Output | Shows | Reads |
|---|---|---|
| Figure 2 | leading-edge proteins of the Figure 1 panel A rows confirmed at the mouse level (singscore p ≤ 0.05, the names in bold there), up to eight per row | 01_Fit, 02_Composition, 03_Enrichment, 05_Sensitivity, 02_Quantification |
| Supplementary Figure 4 (5 pages) | the same heatmap for the other panel A rows and every panel B row, the panel B pages with a bar per trait | same inputs |
| Supplementary Table 2 | every leading-edge protein of every Figure 1 row with its fibre r, flagged `in_figure_2` and `in_supp_4` where a figure draws it | |

| Folder | Holds |
|---|---|
| `a_script/` | `Figure_2.R`, `panels/A_leading_edge.R`; `supp/Supplementary_Figure_4.R`, `supp/panels/S4_A_leading_edge.R` |
| `b_reports/` | `Figure_2.pdf`, `.png`; `supp/Supplementary_Figure_4.pdf` and a PNG per page |
| `c_data/` | `Supplementary_Table_2.xlsx`, written by `Figure_2.R` |
