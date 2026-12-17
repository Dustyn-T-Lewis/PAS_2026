# Figure 1

Which pathways PAS shifts in females, in males and differently by sex.

| Output | Shows | Reads |
|---|---|---|
| Figure 1 | (A) per comparison contrast, the five fgsea sets with the smallest FDR in each direction (FDR ≤ 0.05, kept by `fgsea::collapsePathways`), sorted by NES, then six MitoCarta sets, each drawn in all three contrasts. A set is passed over when 03_Enrichment folded it into a stronger set (two thirds of the smaller leading edge shared). (B) per trait, the three sets that rise with it and the three that fall, over both sexes (fgsea on the association t), none from A, each drawn at every trait in both sexes. Names on the left of each grid; set counts by direction and database under both, on one scale | 03_Enrichment, 05_Sensitivity |
| S1 Figure (11 pages) | data quality (A to C); what drives the proteome (D to F); every protein inside a ring of its contrast's Figure 1A pathways (G, enrichVolcano); top proteins by Π, female against male protein fold changes and pathway NES (H to J); protein calls under each processing variant (K, L); the models of the protein fit as a table, and pathway calls under the main and composition models (M to O); compartments and named hypotheses (P, Q); every leading-edge protein of the panel A pathways in every mouse, one page per block (R) | 01_Filtering, 02_Quantification, 03_Design, 01_Fit, 02_Composition, 03_Enrichment, 04_PCA, 05_Sensitivity |
| S1 Table | one sheet per panel with data, then every filtered precursor and every protein in every mouse (log2, mice ordered VEH_F, PAS_F, VEH_M, PAS_M), every protein in the three comparison contrasts (both universes), every contrast fgsea, every trait fgsea and the protein-trait associations at FDR ≤ 0.10. `S_R_leading_edge` lists the proteins panel R draws, with their pathways | |

| Folder | Holds |
|---|---|
| `a_script/` | `Figure_1.R`, `panels/A_pathways.R` and `B_trait_pathways.R`; `pathway_rows.R`, the row and grid functions Figure 1 and its supplement share; `supp/Supplementary_Figure_1.R`, `supp/panels/A_filtering.R` to `R_leading_edge.R` |
| `b_reports/` | `Figure_1.pdf`, `.png`; `supp/Supplementary_Figure_1.pdf` and a PNG per page |
| `c_data/` | `Supplementary_Table_1.xlsx`, written by `Figure_1.R` |
