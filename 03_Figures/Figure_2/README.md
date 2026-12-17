# Figure 2

Protein complexes and networks: whether the proteins PAS changes sit together.

| Output | Shows | Reads |
|---|---|---|
| Figure 2 | A, the complexes PAS shifts: female and male bars with their 95% intervals, a star at FDR ≤ 0.05 and a bracket where the treatment × sex interaction reaches FDR ≤ 0.05; B and C, the female and male networks of physically linked proteins in one layout each, every linked group boxed and coloured by its GO cellular component | 06_Networks |
| S2 Figure | every measured protein of every complex in panel A: log2 fold change per sex with its 95% interval and a star at FDR ≤ 0.05 | 06_Networks |
| S2 Table | the panels' tables, then link density against degree-matched draws and every link drawn | |

| Folder | Holds |
|---|---|
| `a_script/` | `Figure_2.R`, `panels/A_complexes.R`, `B_female_network.R`, `C_male_network.R`; `network_plot.R`, the network drawing B and C share; `supp/Supplementary_Figure_2.R`, `supp/panels/A_complex_proteins.R` |
| `b_reports/` | `Figure_2.pdf`, `.png`; `supp/Supplementary_Figure_2.pdf`, `.png` |
| `c_data/` | `Supplementary_Table_2.xlsx`, written by `Figure_2.R` |
