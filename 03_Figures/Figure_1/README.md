# Figure 1

Which pathways PAS shifts in females, in males and differently by sex.

| Output | Shows | Reads |
|---|---|---|
| Figure 1 | (A) per comparison contrast, the five fgsea sets with the smallest FDR in each direction (FDR ≤ 0.05, kept by `fgsea::collapsePathways`), sorted by NES, then six MitoCarta sets, each drawn in all three contrasts. (B) per trait, up to three sets per sex that track it (fgsea on the association t), none from A, each drawn at every trait in both sexes. Names on the left of each grid, in bold where the set's singscore differs at the mouse level (p ≤ 0.05); set counts by direction and database under both, on one scale | 03_Enrichment, 05_Sensitivity |
| Supplementary Figure 1 (4 pages) | design and phenotypes (A to E), quality control (F to I), what drives the proteome (J to M), pellet composition and protein-level results (N, O) | 01_Filtering, 02_Quantification, 03_Design, 01_Fit, 02_Composition, 04_PCA |
| Supplementary Figure 2 (4 pages) | top proteins by Π, female against male, and set calls under models A, B and C (A to C); Figure 1 rows under each model (D); processing variants (E, F); compartments and named hypotheses (G, H) | 01_Fit, 03_Enrichment, 05_Sensitivity |
| Supplementary Figure 3 | panel B at greater depth: up to four sets per sex per trait, panel A sets kept, in the three contrasts and at every trait | 03_Enrichment |
| Supplementary Table 1 | one sheet per panel with data, then every protein in the three comparison contrasts (both universes), every contrast fgsea, every trait fgsea and the protein-trait associations at FDR ≤ 0.10 | |

`a_script/supp/design.png` is the study design in Supplementary Figure 1A. It was made by hand, outside the pipeline; no script writes it and `S1_A_design.R` reads it.

| Folder | Holds |
|---|---|
| `a_script/` | `Figure_1.R`, `panels/A_pathways.R` and `B_trait_pathways.R`; `supp/Supplementary_Figure_1.R`, `_2.R` and `_3.R`, `supp/panels/S1_A_design.R` to `S1_O_volcanoes.R`, `S2_A_top_proteins.R` to `S2_H_literature.R`, `S3_A_trait_pathways.R` |
| `b_reports/` | `Figure_1.pdf`, `.png`; `supp/Supplementary_Figure_1.pdf`, `_2.pdf`, `_3.pdf` and a PNG per page |
| `c_data/` | `Supplementary_Table_1.xlsx`, written by `Figure_1.R` |
