# 03_Figures

The paper's figures, laid out as in HRvLR: one folder per main figure, its supplementary figures filed with it.

```
Figure_n/
  a_script/Figure_n.R                      the composite: runs panels/ and supp/, saves, writes the table
  a_script/panels/A_<what>.R               one script per panel, named by its letter
  a_script/supp/Supplementary_Figure_m.R   a supplementary figure filed with Figure n
  a_script/supp/panels/Sm_A_<what>.R       its panels
  b_reports/Figure_n.pdf, .png             180 mm wide, at most 235 mm tall
  b_reports/supp/Supplementary_Figure_m.pdf, _page<k>.png   A4 pages, legend under each
  c_data/Supplementary_Table_n.xlsx        the table behind Figure n and its supplements
  README.md
```

| Folder | Main figure | Supplementary figures | Table |
|---|---|---|---|
| [`Figure_1`](Figure_1/README.md) | Pathways shifted by PAS | 1, study, data and model; 2, proteins, sensitivity and named hypotheses | 1 |
| [`Figure_2`](Figure_2/README.md) | Pathways that track the phenotypes | 3, the full trait grid | 2 |
| [`Figure_3`](Figure_3/README.md) | Proteins behind the main pathway calls | 4, every leading edge | 3 |

A panel script reads saved step outputs, draws one panel and returns `list(plot, data)`, some also `height_mm`; it saves nothing. `data` is the table the panel draws, or a named list of tables. A composite runs its panels with `run_panels()`, lays them out and saves with `save_figure()` or `save_supplement()`. A main figure's composite then runs its supplements' composites (`run_supplements()`) and writes the table from all their panels with `write_figure_table()`. Shared figure code is in `00_Setup/Shared_functions/figures.R` and `tables.R`.

Supplementary legends are written once, in [`supplementary_legends.txt`](supplementary_legends.txt), the numbers that follow the data as `{placeholders}` the script fills. Each page prints its own panels' part under the figure; later pages are headed "Supplementary Figure N, page k."

`Supplementary_Table_n.xlsx`: sheet `index` (each sheet's rows, columns, what it holds and what each column means), then one sheet per drawn panel, main figure first (`A_pathways`, `S1_A_design`; a panel drawing several tables gives one sheet each, `S1_C_effects`), then the full results behind the figure. Built from step `.rds` files only.

Every run copies the figures, tables and this legends file to [`Manuscript/`](../Manuscript/README.md).

## Main figure captions

The main figures print a one-line note per side column; the full captions are here.

**Figure 1. Pathways shifted by PAS.** fgsea on each comparison contrast's moderated t (F, PAS against VEH in females; M, in males; T×S, the female PAS effect minus the male), up to six sets per contrast at FDR ≤ 0.05, one per group of sets sharing a leading edge; MitoCarta sets from the MitoCarta normalisation in their own block. Each set is drawn in all three contrasts and, within each sex, at each trait (fgsea on the protein-trait association t, group means and sv1 fitted). Fill, NES; area, −log10 FDR; black ring, FDR ≤ 0.05; box, the contrast that chose the rows; coloured square, the set's database. Fibre r: Pearson r between the set's leading-edge mean (each protein z-scored across the 20 mice) and the GO:CC contractile muscle fibre score, both with the four group means removed (df 15), at the contrast that chose the row; the shade runs from white at r = 0 to dark grey at |r| = 1. FDR B/C: the larger of the set's fgsea FDRs at that contrast under model B (group means, run depth, MitoCarta share and contractile share) and model C (model A plus the two shares), area and ring as in the grid (Supplementary Figure 2C, D). Bars: distinct sets at FDR ≤ 0.05 per column, up above zero and down below, by database, each column block on its own scale. Codes as in Supplementary Figure 1E.

**Figure 2. Pathways that track the phenotypes.** fgsea on the protein-trait association t within each sex, up to two sets per sex per trait at FDR ≤ 0.05, one per group of sets sharing a leading edge, sets in Figure 1 passed over; drawn and keyed as Figure 1, rows shaded by the sex that chose them and boxed at the trait that chose them. Fibre r as in Figure 1, at the trait that chose the row. The FDR B/C column is empty because models B and C were not fitted for trait associations.

**Figure 3. Proteins behind the main pathway calls.** The 13 Figure 1 rows whose fibre r is below 0.5 in absolute value and whose FDR stays at or below 0.05 under both models B and C, each at the contrast that chose it: up to eight of the set's leading-edge proteins, those with the largest absolute log2 fold change there. Cells, log2 abundance minus the protein's mean over its own sex's vehicle mice, clipped at ±1.5; MitoCarta sets from the MitoCarta normalisation. A white dot marks a mouse in which the protein was not detected (limpa's estimate). Mice 1 to 5 within each group; top bars, group, contractile muscle fibre score (GO:CC, z within sex) and the MitoCarta share of signal. Left strips: the Figure 1 block, then the protein's own |fibre r| (white at 0, dark grey at 1), which shows when a row passes on its whole leading edge but its largest changes are contractile proteins. Slice titles, the contrast that chose the row, NES and FDR. Supplementary Figure 4 draws every Figure 1 and Figure 2 row.

## Run

From the repo root, `Rscript 03_Figures/Figure_1/a_script/Figure_1.R` draws Figure 1, Supplementary Figures 1 and 2 and Supplementary Table 1; `run_all.R` runs all three main figures. A supplementary composite also runs alone and redraws its figure without touching the table. A panel script runs alone and returns its list without saving.
