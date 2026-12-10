# Figure 1

Which pathways PAS shifts in females, in males and differently by sex.

| Output | Shows | Reads |
|---|---|---|
| Figure 1 | (A) per comparison contrast, the five fgsea sets with the smallest FDR in each direction (FDR ≤ 0.05, kept by `fgsea::collapsePathways`), sorted by NES, then six MitoCarta sets, each drawn in all three contrasts. A set is passed over when two thirds of its leading edge is a stronger set's in the same block. (B) per trait, the three sets that rise with it and the three that fall, over both sexes (fgsea on the association t), none from A, each drawn at every trait in both sexes. Names on the left of each grid; set counts by direction and database under both, on one scale | 03_Enrichment, 05_Sensitivity |
| Supplementary Figure 1 (11 pages) | data quality (A to D); what drives the proteome (E to G); protein-level results (H to J); protein calls under each processing variant and model (K, L); the models that change the covariates, drawn as a design flow, and each one's fold changes against the baseline (M, N; their protein counts and standard errors are in sheet `S_M_results`); pathway calls under models A, B and C (O, P); compartments and named hypotheses (Q, R); every leading-edge protein of the panel A pathways in every mouse, one page per block (S) | 01_Filtering, 02_Quantification, 03_Design, 01_Fit, 02_Composition, 03_Enrichment, 04_PCA, 05_Sensitivity |
| Supplementary Table 1 | one sheet per panel with data, then every protein in the three comparison contrasts (both universes), every contrast fgsea, every trait fgsea and the protein-trait associations at FDR ≤ 0.10. `S_Q_leading_edge` lists the proteins panel Q draws, with their pathways | |

| Folder | Holds |
|---|---|
| `a_script/` | `Figure_1.R`, `panels/A_pathways.R` and `B_trait_pathways.R`; `pathway_rows.R`, the row and grid functions Figure 1 and its supplement share; `supp/Supplementary_Figure_1.R`, `supp/covariate_models.R` (the model names and colours panels M and N share), `supp/panels/A_filtering.R` to `S_leading_edge.R` |
| `b_reports/` | `Figure_1.pdf`, `.png`; `supp/Supplementary_Figure_1.pdf` and a PNG per page |
| `c_data/` | `Supplementary_Table_1.xlsx`, written by `Figure_1.R` |
