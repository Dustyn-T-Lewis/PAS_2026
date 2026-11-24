# 05_Manuscript

The paper's figures. `a_script/` holds one script per figure; each runs its panels from [`04_Figures`](../04_Figures/README.md), lays them out and writes the PDF and 300 dpi PNG to `b_reports/` and a workbook to `c_data/<figure>.xlsx`. A workbook opens on `read_me`, which names each panel's sheet or, when its table is already a sheet of the step that computed it, that step workbook and sheet. Main figures are 180 mm wide and at most 235 mm tall.

Supplementary figures follow HRvLR's layout: one per main figure or topic, A4 portrait pages, panels lettered A, B, C on across the pages. Their legends are written once, in [`supplementary_legends.txt`](supplementary_legends.txt), with the numbers that follow the data as `{placeholders}` the script fills; each page prints its own panels' part under the figure, the first page headed by the figure's title and the later ones by "Supplementary Figure N, page k." A figure of several pages has one PDF and a PNG per page (`<figure>_page1.png`, ...).

| Figure | Shows | Pages | Source |
|---|---|---|---|
| Figure 1 | Pathway sets each contrast shows (fgsea FDR ≤ 0.05, one per group sharing a leading edge, up to 6 per contrast), drawn in every contrast and at every trait, each row's fibre r and model B/C FDR beside it; set counts by direction and database | 1 | 03_Enrichment, 05_Sensitivity |
| Figure 2 | Pathway sets that follow each phenotype within each sex, up to 2 per sex per trait, Figure 1 sets skipped, with fibre r | 1 | 03_Enrichment |
| Figure 3 | Leading-edge proteins per mouse for the 13 Figure 1 rows with \|fibre r\| < 0.5 that hold at FDR ≤ 0.05 under models B and C | 1 | 01_Fit, 02_Composition, 03_Enrichment, 05_Sensitivity |
| Supplementary Figure 1 | Study, data and model: design, phenotype PCA, effects and values, codes (A to E); filtering, run depth, normalisation, MitoCarta share (F to I); proteome PCA before and after sv1, PERMANOVA with sv1 as a term, covariate hold, pellet composition (J to N); component R², protein counts, volcanoes (O to Q) | 4 | 01_Filtering, 02_Quantification, 03_Design, 01_Fit, 02_Composition, 04_PCA |
| Supplementary Figure 2 | Behind Figure 1: top proteins by Π, female against male (A, B); calls and Figure 1 rows under models A, B and C (C, D); processing variants (E, F); compartments and named hypotheses (G, H) | 4 | 01_Fit, 03_Enrichment, 05_Sensitivity |
| Supplementary Figure 3 | Behind Figure 2: the trait grid at 4 sets per sex per trait, Figure 1 sets kept | 1 | 03_Enrichment |
| Supplementary Figure 4 | Behind Figure 3: leading-edge proteins of every Figure 1 and Figure 2 row | 4 | as Figure 3 |
| Supplementary Figure 5 | Exploratory: CORUM complexes and MitoCarta pathways by singscore | 1 | 01_Fit |
| Supplementary Figure 6 | Exploratory: WGCNA modules, which are unstable and reach no FDR ≤ 0.05 (tests, eigengenes, stability; soft power, nuisance checks, content) | 2 | 06_Modules, 01_Fit |

## Supplementary tables

The tables are the step workbooks, so no table is held twice: protein contrasts, `02_Statistics/01_Fit/c_data/01_fit.xlsx` sheet `protein_contrasts`; fgsea, `03_enrichment.xlsx` sheets `fgsea` and `association_fgsea`, with `fibre_r` and `protein_fibre_r`; phenotype effects, `01_fit.xlsx` sheets `phenotype_effects` and `phenotype_interaction`; modules, `06_modules.xlsx` sheet `membership` and `01_fit.xlsx` sheets `module_contrasts` and `module_associations`; sensitivity, `05_sensitivity.xlsx` sheets `counts` and `set_fdr`.

## Main figure captions

The main figures print a one-line note per side column; the full captions are here.

**Figure 1. Pathways shifted by PAS.** fgsea on each comparison contrast's moderated t (F, PAS against VEH in females; M, in males; T×S, the female PAS effect minus the male), up to six sets per contrast at FDR ≤ 0.05, one per group of sets sharing a leading edge; MitoCarta sets from the MitoCarta normalisation in their own block. Each set is drawn in all three contrasts and, within each sex, at each trait (fgsea on the protein-trait association t, group means and sv1 fitted). Fill, NES; area, −log10 FDR; black ring, FDR ≤ 0.05; box, the contrast that chose the rows; coloured square, the set's database. Fibre r: Pearson r between the set's leading-edge mean (each protein z-scored across the 20 mice) and the GO:CC contractile muscle fibre score, both with the four group means removed (df 15), at the contrast that chose the row; the shade runs from white at r = 0 to dark grey at |r| = 1. FDR B/C: the larger of the set's fgsea FDRs at that contrast under model B (group means, run depth, MitoCarta share and contractile share) and model C (model A plus the two shares), area and ring as in the grid (Supplementary Figure 2C, D). Bars: distinct sets at FDR ≤ 0.05 per column, up above zero and down below, by database, each column block on its own scale. Codes as in Supplementary Figure 1E.

**Figure 2. Pathways that track the phenotypes.** fgsea on the protein-trait association t within each sex, up to two sets per sex per trait at FDR ≤ 0.05, one per group of sets sharing a leading edge, sets in Figure 1 passed over; drawn and keyed as Figure 1, rows shaded by the sex that chose them and boxed at the trait that chose them. Fibre r as in Figure 1, at the trait that chose the row. The FDR B/C column is empty because models B and C were not fitted for trait associations.

**Figure 3. Proteins behind the main pathway calls.** The 13 Figure 1 rows whose fibre r is below 0.5 in absolute value and whose FDR stays at or below 0.05 under both models B and C, each at the contrast that chose it: up to eight of the set's leading-edge proteins, those with the largest absolute log2 fold change there. Cells, log2 abundance minus the protein's mean over its own sex's vehicle mice, clipped at ±1.5; MitoCarta sets from the MitoCarta normalisation. A white dot marks a mouse in which the protein was not detected (limpa's estimate). Mice 1 to 5 within each group; top bars, group, contractile muscle fibre score (GO:CC, z within sex) and the MitoCarta share of signal. Left strips: the Figure 1 block, then the protein's own |fibre r| (white at 0, dark grey at 1), which shows when a row passes on its whole leading edge but its largest changes are contractile proteins. Slice titles, the contrast that chose the row, NES and FDR. Supplementary Figure 4 draws every Figure 1 and Figure 2 row.

## Run

`Rscript 05_Manuscript/a_script/Supplementary_Figure_1.R` from the repo root, or all of them through `run_all.R`.
