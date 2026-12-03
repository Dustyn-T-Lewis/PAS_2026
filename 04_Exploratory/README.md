# 04_Exploratory

Analyses that were run and are not in the manuscript. Same layout as `03_Figures`: `a_script/` (composite and `panels/`), `b_reports/` (A4 pages with their legend), `c_data/Exploratory_Table.xlsx` (index, one sheet per panel, the full results). Legends are in [`exploratory_legends.txt`](exploratory_legends.txt). Nothing here is copied to `Manuscript/`.

| Folder | Shows | Why it is out |
|---|---|---|
| [`Complexes`](Complexes/README.md) | CORUM complexes and MitoCarta pathways scored per mouse (singscore) | rows chosen on uncorrected p |
| [`Modules`](Modules/README.md) | WGCNA co-abundance modules | unstable (10 of 15 never re-form) and no module test at FDR ≤ 0.05 |

Run from the repo root: `Rscript 04_Exploratory/Modules/a_script/Modules.R`, or all through `run_all.R`.
