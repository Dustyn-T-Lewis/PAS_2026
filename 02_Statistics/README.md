# 02_Statistics

Every model and test, run once on all 20 mice after `01_Processing`. The figures read these results and refit nothing. Steps run in number order.

| Step | Holds |
|---|---|
| [`01_Fit`](01_Fit/README.md) | protein, score and module contrasts; phenotype effects and associations |
| [`02_Composition`](02_Composition/README.md) | pellet composition scores and shares, and their PAS tests |
| [`03_Enrichment`](03_Enrichment/README.md) | fgsea per contrast and per phenotype, side lists, the contractile check on shown sets |
| [`04_PCA`](04_PCA/README.md) | PCA and PERMANOVA of the proteome, with sv1 as a PERMANOVA term, and of the phenotypes |
| [`05_Sensitivity`](05_Sensitivity/README.md) | protein results refitted under other choices; models B and C with fgsea |
| [`06_Networks`](06_Networks/README.md) | complexes with repeats folded, STRING physical networks per sex, link density and module pathways |
