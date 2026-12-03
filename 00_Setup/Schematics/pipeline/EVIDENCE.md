# Evidence: pipeline

Repo state read 2026-12-01 on branch refactor/manuscript-layout (figure layout moved to 03_Figures, 04_Exploratory and Manuscript/; every element rechecked against the files below).

| Drawn element | Source |
|---|---|
| Run order 01_Processing -> 02_Statistics -> 03_Figures and 04_Exploratory; chip "Rscript run_all.R" | `run_all.R`, vectors `processing`, `statistics`, `figures`, and its header comment |
| 00_Setup inputs: report.parquet, report_stats.xlsx, metadata.csv, phenotypes.xlsx, MitoCarta 3.0 (`Mouse.MitoCarta3.0.xls`), CORUM 5.3 (`corum_complete.txt`), STRING v12 (`STRING_v12/`) | `ls 00_Setup/Input`; `00_Setup/Input/README.md` table. `VEH_PAS_HLI_Master Data.xlsx` is read by nothing (README), so not drawn |
| Shared_functions | `00_Setup/Shared_functions/` (helpers.R, figures.R, tables.R) |
| Six processing steps | `run_all.R` `processing`; folder names `01_Processing/0N_*` (04 Gene sets = `04_Gene_Sets`) |
| 1,962 proteins, 595 in MitoCarta | `01_Processing/02_Quantification/c_data/proteins.rds`: `dim(E_norm$full)` = 1962 x 20, `dim(E_norm$mito)` = 595 x 20 |
| Five statistics steps | `run_all.R` `statistics`; folders `02_Statistics/01_Fit` ... `05_Sensitivity` |
| "run once on all 20 mice" | `02_Statistics/README.md` first line; 20 columns in `proteins.rds` |
| The three questions and their contrasts | `README.md` first paragraph; `00_Setup/Shared_functions/helpers.R` `COMPARISON_CONTRASTS` (PAS_vs_VEH_female, PAS_vs_VEH_male, treatment_by_sex) |
| 03_Figures: Figure 1 with Supplementary Figures 1, 2; Figure 2 with 3; Figure 3 with 4; "supplements filed under each figure" | `ls 03_Figures/Figure_*/a_script/supp`; `00_Setup/Shared_functions/figures.R` `FIGURE_OF`; `03_Figures/README.md` table |
| Manuscript/ card, "copies of figures, tables, legends" | `figures.R` `to_manuscript()` called by `save_figure()`, `save_supplement()` and `tables.R` `write_figure_table()`; `Manuscript/README.md` |
| 04_Exploratory: Complexes, Modules; "not in the manuscript" | `ls 04_Exploratory`; `04_Exploratory/README.md` |
| Footer: a_script/, b_reports/, c_data/, README.md | `README.md` Conventions, first bullet |
