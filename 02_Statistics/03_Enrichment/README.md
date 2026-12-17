# 03_Enrichment

Runs every pathway test once, per contrast and per phenotype, so the figures only slice the results.

| | |
|---|---|
| Reads | `01_Processing/04_Gene_Sets/c_data/gene_sets.rds`, `02_Statistics/01_Fit/c_data/fit.rds`, `02_Statistics/02_Composition/c_data/composition.rds` |
| Writes | `c_data/03_enrichment.xlsx`, `c_data/enrichment.rds`, `b_reports/03_enrichment.pdf` |
| Run | `Rscript 02_Statistics/03_Enrichment/a_script/03_enrichment.R` |

## Method

- Every fgsea test, contrast or phenotype, main or side list, runs through `fgsea_of()` (00_Setup helpers): fgsea multilevel with nPermSimple 10000, seeded on every call, BH within contrast and collection. At fgsea's default of 1000 a set with one-sided gene statistics can come back without a p-value and drop out of the BH correction unnoticed; the step stops if any set in the size window comes back without one.
- Contrasts: each contrast's moderated t, one protein per gene by abundance, named by its first DIA-NN gene symbol (the name singscore uses); GO:BP, Reactome, Hallmark and KEGG LEGACY in the full proteome, MitoCarta in the mitochondrial universe.
- Each fgsea row carries the set's singscore contrast from 01_Fit, tested across mice. fgsea permutes genes, so its FDR is too small when the genes of a set are correlated; the singscore test permutes no genes and is the check on it.
- Shown sets: within each test, the sets at FDR ≤ 0.05 that `fgsea::collapsePathways()` keeps (`fgsea_of()`, 00_Setup helpers). Taken in order of p, a set is dropped when a more significant set explains it: it is no longer enriched (p > 0.05) among that set's genes or among the genes outside it. The collections of a universe are collapsed together. It removes redundancy and keeps related sets that each hold their own signal, so near-synonyms can both be shown.
- Phenotypes: fgsea on each protein's association t, per sex and phenotype.
- Folding (`folded_into`): Figure 1 lists a shown set once per test and direction. Taken strongest first (FDR, then p), a set whose leading edge shares two thirds of the smaller of the two leading edges with a stronger set is folded into it, so two databases' names for the same proteins take one row. Trait sets are folded over both sexes.
- `set_counts`: sets at FDR ≤ 0.05 per test, direction and database, all and shown; the count bars of Figure 1 draw them.
- Side lists: GO Slim compartments and the 19 literature and ROS sets, BH within each list, without the shown step; a compartment holding more than half the ranked genes is skipped, which drops organelle.
- Contractile check (`fibre_r`): for every shown set, its leading-edge proteins z-scored across the 20 mice and averaged per mouse, then Pearson r with the GO:CC contractile muscle fibre score (02_Composition), both with the four group means removed, df 15. It is not corrected for multiplicity; a set holding fibre-score members correlates partly by construction.

## Results

- Sets at FDR ≤ 0.05 / shown / left after folding: female 190 / 33 / 18 (full) and 2 / 2 / 1 (MitoCarta); male 98 / 30 / 21 and none; interaction 104 / 27 / 17 and 7 / 5 / 4.
- Phenotype associations at FDR ≤ 0.05 / shown: female 622 / 219, male 677 / 193.
- Contractile check, |r| ≥ 0.5 (all at p ≤ 0.05): 32 of the 97 shown contrast sets and 124 of the 412 shown phenotype sets.
