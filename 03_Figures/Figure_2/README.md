# Figure 2

Which pathways move with each phenotype within each sex.

| Output | Shows | Reads |
|---|---|---|
| Figure 2 | fgsea sets at FDR ≤ 0.05 on the protein-trait association t, up to two per sex per trait, sets in Figure 1 passed over, with fibre r and the leading-edge share | 03_Enrichment, 05_Sensitivity |
| Supplementary Figure 3 (1 page) | the same grid at four sets per sex per trait, Figure 1 sets kept | 03_Enrichment |
| Supplementary Table 2 | Supplementary Figure 3's rows and cells with Figure 2's sets flagged, every association fgsea, and the protein associations at FDR ≤ 0.10 plus every leading-edge protein of a Figure 2 row | 01_Fit, 03_Enrichment |

Figure 2 has no sheet of its own: every set it draws is a row of Supplementary Figure 3, flagged `in_figure_2`.

| Folder | Holds |
|---|---|
| `a_script/` | `Figure_2.R`, `panels/A_trait_pathways.R`; `supp/Supplementary_Figure_3.R`, `supp/panels/S3_A_trait_pathways.R` |
| `b_reports/` | `Figure_2.pdf`, `.png`; `supp/Supplementary_Figure_3.pdf`, `.png` |
| `c_data/` | `Supplementary_Table_2.xlsx`, written by `Figure_2.R` |
