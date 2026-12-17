# 04_PCA

Asks what shapes the whole proteome: sex, treatment, their interaction or the pellet's mitochondrial share. The results are context for the three comparisons; they test none of them.

| | |
|---|---|
| Reads | `01_Processing/02_Quantification/c_data/proteins.rds`, `01_Processing/03_Design/c_data/design.rds` |
| Writes | `c_data/04_pca.xlsx`, `c_data/pca.rds`, `b_reports/04_pca.pdf` |
| Run | `Rscript 02_Statistics/04_PCA/a_script/04_pca.R` |

## Method

- `prcomp` on the normalised full proteome, centred without scaling.
- PERMANOVA with sv1 as the first sequential term, `adonis2(dist ~ sv1 + sex * treatment)` on the unadjusted values, same permutations and seed. Testing after `removeBatchEffect` would count 16 residual df where sv1 has used one, and limma's help says that output is not for linear modelling.
- `vegan::adonis2` (Euclidean, 999 permutations, sequential terms: sex, treatment, treatment × sex); `betadisper` by group; `envfit` of the MitoCarta share on PC1 and PC2.

## Results

- Proteome: sex R² 0.39 (p 0.001), treatment 0.04 (p 0.29), interaction 0.04 (p 0.24); dispersion alike (p 0.49). The MitoCarta share fits PC1 and PC2 with R² 0.91.
- sv1 fitted first: sv1 R² 0.22 (p 0.001), then sex 0.31 (p 0.001), treatment 0.04 (p 0.19), interaction 0.03 (p 0.23), 15 residual df. The conclusion is the one without sv1: sex dominates and treatment does not reach p 0.05.
- Sex and pellet composition coincide on PC1, so this step cannot separate them.
