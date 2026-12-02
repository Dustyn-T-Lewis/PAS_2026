# Figure 1

Which pathways PAS shifts in females, in males and differently by sex.

- **Figure 1.** fgsea sets at FDR ≤ 0.05 per comparison contrast, one per group sharing a leading edge, up to six per contrast, drawn in every contrast and at every trait, with each row's fibre r and model B/C FDR; set counts by direction and database. Reads 03_Enrichment, 05_Sensitivity.
- **Supplementary Figure 1** (4 pages). Study, data and model: design and phenotypes (A to E), quality control (F to I), what drives the proteome (J to N), protein-level results (O to Q). Reads 01_Filtering, 02_Quantification, 03_Design, 01_Fit, 02_Composition, 04_PCA.
- **Supplementary Figure 2** (4 pages). Behind Figure 1: top proteins by Π and female against male (A, B), calls and Figure 1 rows under models A, B and C (C, D), processing variants (E, F), compartments and named hypotheses (G, H). Reads 01_Fit, 03_Enrichment, 05_Sensitivity.
- **Supplementary Table 1.** One sheet per panel above, then every protein contrast (both universes) and every contrast fgsea.

`assets/design.png` is the image in Supplementary Figure 1A, drawn from `assets/design_spec/`.

| Folder | Holds |
|---|---|
| `a_script/` | `Figure_1.R`, `panels/A_pathways.R`; `supp/Supplementary_Figure_1.R` and `_2.R`, `supp/panels/S1_A_design.R` to `S1_Q_volcanoes.R`, `S2_A_top_proteins.R` to `S2_H_literature.R` |
| `b_reports/` | `Figure_1.pdf`, `.png`; `supp/Supplementary_Figure_1.pdf`, `_2.pdf` and a PNG per page |
| `c_data/` | `Supplementary_Table_1.xlsx`; one `.rds` per script, the panel tables the workbook is built from |
