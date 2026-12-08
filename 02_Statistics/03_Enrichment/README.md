# 03_Enrichment

Runs every pathway test once, per contrast and per phenotype, so the figures only slice the results.

| | |
|---|---|
| Reads | `01_Processing/04_Gene_Sets/c_data/gene_sets.rds`, `02_Statistics/01_Fit/c_data/fit.rds`, `02_Statistics/02_Composition/c_data/composition.rds` |
| Writes | `c_data/03_enrichment.xlsx`, `c_data/enrichment.rds`, `b_reports/03_enrichment.pdf` |
| Run | `Rscript 02_Statistics/03_Enrichment/a_script/03_enrichment.R` |

## Method

- Every fgsea test, contrast or phenotype, main or side list, runs through `fgsea_ranked()` (00_Setup helpers): fgsea with nPermSimple 10000, seeded on every call, BH within contrast and collection. At fgsea's default of 1000 a set with one-sided gene statistics can come back without a p-value and drop out of the BH correction unnoticed; the step stops if any set in the size window comes back without one.
- Contrasts: each contrast's moderated t, one protein per gene by abundance, named by its first DIA-NN gene symbol (the name singscore uses); GO:BP, Reactome, Hallmark and KEGG LEGACY in the full proteome, MitoCarta in the mitochondrial universe.
- Each fgsea row carries the set's singscore contrast from 01_Fit, tested across mice. fgsea permutes genes, so its FDR is too small when the genes of a set are correlated; the singscore test permutes no genes and is the check on it.
- Shown sets: within each test, the sets at FDR ≤ 0.05 that `fgsea::collapsePathways()` keeps (`fgsea_of()`, 00_Setup helpers). Taken in order of p, a set is dropped when a more significant set explains it: it is no longer enriched (p > 0.05) among that set's genes or among the genes outside it. The collections of a universe are collapsed together. It removes redundancy and keeps related sets that each hold their own signal, so near-synonyms can both be shown.
- Phenotypes: fgsea on each protein's association t, per sex and phenotype.
- Side lists: GO Slim compartments and the 19 literature and ROS sets, BH within each list; a compartment holding more than half the ranked genes is skipped, which drops organelle.
- Contractile check (`fibre_r`): for every shown set, its leading-edge proteins z-scored across the 20 mice and averaged per mouse, then Pearson r with the GO:CC contractile muscle fibre score (02_Composition), both with the four group means removed, df 15. `protein_fibre_r` gives the same r for every protein, for the heatmaps' protein strip. Neither is corrected for multiplicity; a set holding fibre-score members correlates partly by construction.

## Results

- Sets at FDR ≤ 0.05 / shown: female 190 / 33 (full) and 2 / 2 (MitoCarta); male 98 / 30 and 0; interaction 104 / 27 and 7 / 5.
- Phenotype associations at FDR ≤ 0.05 / shown: female 770 / 230, male 674 / 207.
- Moving from enrichVolcano's default nPermSimple and seeding to nPermSimple 10000 kept NES and p close but moved sets near FDR 0.05: 51 contrast calls and 141 association calls crossed the line. The two sets the default had dropped (female `conductance_sol_pyr`, GO:BP organophosphate and small molecule metabolic process) are back, at FDR 0.71 and 0.77.
- Contractile check, |r| ≥ 0.5 (all at p ≤ 0.05): 32 of the 97 shown contrast sets and 131 of the 437 shown phenotype sets; 192 of the 1,962 proteins.
- Ranking genes by DIA-NN's first symbol instead of enrichVolcano's own accession lookup (2026-12) brought 17 genes back into the full-proteome ranking that the lookup renamed or merged (among them Ahcy, Tmem30a, Actc1 and Kgd4, which the lookup had turned into a duplicate Mrps36). It moved sets near FDR 0.05: 33 contrast and 138 association calls crossed the line.
