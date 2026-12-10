# Figure 2

Protein complexes and networks: whether the proteins PAS changes sit together.

| Output | Shows | Reads |
|---|---|---|
| Figure 2 | A, the complexes PAS shifts: one bar per contrast (female, male, treatment × sex) with its 95% interval, the male and interaction bars pale where the complex was not detected in males; B and C, the female and male networks of physically linked proteins, one cell per linked group, each module named by its strongest GO:BP set | 06_Networks |
| Supplementary Figure 2 | every measured protein of every complex in panel A: log2 fold change per sex with its 95% interval | 06_Networks |
| Supplementary Table 2 | the panels' tables, then link density against degree-matched draws, every link drawn and every module's over-represented sets | |

| Folder | Holds |
|---|---|
| `a_script/` | `Figure_2.R`, `panels/A_complexes.R`, `B_female_network.R`, `C_male_network.R`; `network_plot.R`, the network drawing B and C share; `supp/Supplementary_Figure_2.R`, `supp/panels/A_complex_proteins.R` |
| `b_reports/` | `Figure_2.pdf`, `.png`; `supp/Supplementary_Figure_2.pdf`, `.png` |
| `c_data/` | `Supplementary_Table_2.xlsx`, written by `Figure_2.R` |
