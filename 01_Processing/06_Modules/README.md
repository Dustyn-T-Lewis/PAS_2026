# 06_Modules

Co-abundance modules by WGCNA on the full proteome with sv1 removed. `02_Statistics/01_Fit` tests the eigengenes.

| | |
|---|---|
| Reads | `01_Processing/02_Quantification/c_data/proteins.rds`, `01_Processing/03_Design/c_data/design.rds`, `01_Processing/04_Gene_Sets/c_data/gene_sets.rds` |
| Writes | `c_data/06_modules.xlsx`, `c_data/modules.rds`, `b_reports/06_modules.pdf` |
| Run | `Rscript 01_Processing/06_Modules/a_script/06_modules.R` |

## Method

- Input: all 1,962 proteins after `limma::removeBatchEffect(covariates = sv1, design = ~0 + group)`.
- Modules are built on that matrix centred within each group, so group differences cannot define a module. Eigengenes come from the uncentred matrix, so group differences stay testable.
- Network: signed, bicor (maxPOutliers 0.05), `blockwiseModules` with minModuleSize 30, mergeCutHeight 0.25, deepSplit 2 and the PAM stage. Power is the first at which the signed scale-free fit reaches 0.85, else 16 (WGCNA FAQ for 20 to 30 samples).
- Checks: each eigengene's Pearson r with sv1 (before and after removal), log2 run depth, the MitoCarta share and the contractile muscle fibre score, both sides centred on their group means.
- Content: `fgsea::fora` of each module against every detected gene, on the tested Hallmark, Reactome, GO:BP and MitoCarta sets.
- Stability: 50 rebuilds on four mice per group; per module, the best-match Jaccard and the share of draws with Jaccard ≥ 0.5.

## Results

- Power 16; 15 modules of 34 to 285 proteins; 558 proteins in no module (grey).
- Median best-match Jaccard 0.17 to 0.48; only turquoise (0.38) and brown (0.36) re-form in more than a tenth of the draws, and 10 of the 15 never re-form.
- No eigengene test in 01_Fit reaches FDR ≤ 0.05 (smallest 0.17), so the modules are drawn in `04_Exploratory/Modules` as exploratory and left out of the manuscript.
