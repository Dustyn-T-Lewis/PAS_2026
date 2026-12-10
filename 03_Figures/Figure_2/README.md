# Figure 2

The proteins behind the pathway calls: at the group level in the figure, mouse by mouse in its supplement.

| Output | Shows | Reads |
|---|---|---|
| Figure 2 | one row per Figure 1 panel A pathway confirmed at the mouse level (singscore p ≤ 0.05), one box per leading-edge protein (up to eight), split female and male and filled by log2 fold change | 01_Fit, 02_Composition, 03_Enrichment, 05_Sensitivity, 02_Quantification |
| Supplementary Figure 4 (6 pages) | per-mouse heatmaps of the leading-edge proteins of every panel A and panel B row, the panel B pages with a bar per trait | same inputs |
| Supplementary Table 2 | every leading-edge protein of every Figure 1 row with its fibre r, flagged `in_figure_2` and `in_supp_4` where a figure draws it | |

| Folder | Holds |
|---|---|
| `a_script/` | `Figure_2.R`, `panels/A_pathway_proteins.R`; `supp/Supplementary_Figure_4.R`, `supp/panels/S4_A_leading_edge.R` |
| `b_reports/` | `Figure_2.pdf`, `.png`; `supp/Supplementary_Figure_4.pdf` and a PNG per page |
| `c_data/` | `Supplementary_Table_2.xlsx`, written by `Figure_2.R` |
