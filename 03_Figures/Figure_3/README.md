# Figure 3

The proteins behind the main pathway calls, per mouse.

| Output | Shows | Reads |
|---|---|---|
| Figure 3 | leading-edge proteins of the Figure 1 rows with absolute fibre r below 0.5 that hold at FDR ≤ 0.05 under models B and C, up to eight per row | 01_Fit, 02_Composition, 03_Enrichment, 05_Sensitivity, 02_Quantification |
| Supplementary Figure 4 (3 pages) | the same heatmap for the other Figure 1 rows and every Figure 2 row, the Figure 2 pages with a bar per trait | same inputs |
| Supplementary Table 3 | every leading-edge protein of every Figure 1 and Figure 2 row with its fibre r, flagged `in_figure_3` and `in_supp_4` where a figure draws it | |

| Folder | Holds |
|---|---|
| `a_script/` | `Figure_3.R`, `panels/A_leading_edge.R`; `supp/Supplementary_Figure_4.R`, `supp/panels/S4_A_leading_edge.R` |
| `b_reports/` | `Figure_3.pdf`, `.png`; `supp/Supplementary_Figure_4.pdf` and a PNG per page |
| `c_data/` | `Supplementary_Table_3.xlsx`, written by `Figure_3.R` |
