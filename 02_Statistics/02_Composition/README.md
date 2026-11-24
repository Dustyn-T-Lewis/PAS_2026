# 02_Composition

Scores what went into each pellet besides mitochondria and tests whether PAS changed it within each sex. A PAS effect on the pellet mix could pass for a change in the tissue. 03_Enrichment, 04_PCA and 05_Sensitivity read the per-mouse table.

| | |
|---|---|
| Reads | `01_Processing/02_Quantification/c_data/proteins.rds`, `01_Processing/04_Gene_Sets/c_data/gene_sets.rds`, `00_Setup/Input/report.parquet` (haemoglobin) |
| Writes | `c_data/02_composition.xlsx`, `c_data/composition.rds`, `b_reports/02_composition.pdf` |
| Run | `Rscript 02_Statistics/02_Composition/a_script/02_composition.R` |

## Method

- GO:CC scores (contractile muscle fibre, sarcoplasmic reticulum membrane, blood microparticle, basement membrane, myelin sheath): mean of z-scored log2 abundance over the set's proteins detected in at least 15 of 20 mice.
- Shares of signal: MitoCarta (from 02_Quantification); contractile, the protein groups with any gene in the GO:CC contractile set, computed the same way; haemoglobin, removed from the proteome as a contaminant, from the report's precursor signal.
- Welch t, PAS against vehicle within each sex, with the difference and its 95% CI.

## Results

- Proteins scored: contractile muscle fibre 53, blood microparticle 23, basement membrane 8, sarcoplasmic reticulum membrane 7, myelin sheath 7.
- Females: the sarcoplasmic reticulum membrane score rises with PAS (+0.59, 95% CI 0.16 to 1.02, p 0.014).
- Males: the contractile muscle fibre score falls with PAS (−0.42, 95% CI −0.75 to −0.08, p 0.023).
- No share of signal changes in either sex (p ≥ 0.19).
