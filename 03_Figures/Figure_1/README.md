# Figure 1

Which pathways PAS shifts in females, in males and differently by sex.

| Output | Shows | Reads |
|---|---|---|
| Figure 1 | (A) per comparison contrast, the five fgsea sets with the smallest FDR in each direction (FDR ≤ 0.05, kept by `fgsea::collapsePathways`), sorted by NES, then six MitoCarta sets, each drawn in all three contrasts. A set is passed over when two thirds of its leading edge is a stronger set's in the same block. (B) per trait, the three sets that rise with it and the three that fall, over both sexes (fgsea on the association t), none from A, each drawn at every trait in both sexes. Names on the left of each grid; set counts by direction and database under both, on one scale | 03_Enrichment, 05_Sensitivity |
| Supplementary Figure 1 (4 pages) | design and phenotypes (A to E), quality control (F to I), what drives the proteome (J to M), pellet composition and protein-level results (N, O) | 01_Filtering, 02_Quantification, 03_Design, 01_Fit, 02_Composition, 04_PCA |
| Supplementary Figure 2 (4 pages) | top proteins by Π, female against male, and set calls under models A, B and C (A to C); Figure 1 rows under each model (D); processing variants (E, F); compartments and named hypotheses (G, H) | 01_Fit, 03_Enrichment, 05_Sensitivity |
| Supplementary Figure 3 | panel B at greater depth: four sets up and four down per trait, panel A sets kept, in the three contrasts and at every trait | 03_Enrichment |
| Supplementary Figure 4 (4 pages) | every leading-edge protein of every panel A row at the group level: one box per protein, split female and male, filled by log2 fold change; one page per block | 01_Fit, 03_Enrichment |
| Supplementary Figure 5 (39 pages) | the same proteins mouse by mouse, for every panel A and panel B row, with the mice in which a protein was not detected | 01_Fit, 02_Composition, 03_Enrichment, 02_Quantification |
| Supplementary Table 1 | one sheet per panel with data, then every protein in the three comparison contrasts (both universes), every contrast fgsea, every trait fgsea, the protein-trait associations at FDR ≤ 0.10 and every leading-edge protein of every Figure 1 row (`leading_edges`) | |

`a_script/supp/design.png` is the study design in Supplementary Figure 1A. It was made by hand, outside the pipeline; no script writes it and `S1_A_design.R` reads it.

| Folder | Holds |
|---|---|
| `a_script/` | `Figure_1.R`, `panels/A_pathways.R` and `B_trait_pathways.R`; `supp/Supplementary_Figure_1.R` to `_5.R`, `supp/panels/S1_A_design.R` to `S1_O_volcanoes.R`, `S2_A_top_proteins.R` to `S2_H_literature.R`, `S3_A_trait_pathways.R`, `S4_A_pathway_proteins.R`, `S5_A_leading_edge.R` |
| `b_reports/` | `Figure_1.pdf`, `.png`; `supp/Supplementary_Figure_1.pdf` to `_5.pdf` and a PNG per page |
| `c_data/` | `Supplementary_Table_1.xlsx`, written by `Figure_1.R` |
