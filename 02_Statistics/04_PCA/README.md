# 04_PCA

Asks what shapes the whole proteome and the phenotypes: sex, treatment, their interaction or the pellet's mitochondrial share. The results are context for the three comparisons; they test none of them.

| | |
|---|---|
| Reads | `02_Statistics/01_Fit/c_data/fit.rds`, `01_Processing/01_Filtering/c_data/precursors_filtered.rds`, `01_Processing/03_Design/c_data/design.rds`, `02_Statistics/02_Composition/c_data/composition.rds` |
| Writes | `c_data/04_pca.xlsx`, `c_data/pca.rds`, `b_reports/04_pca.pdf` |
| Run | `Rscript 02_Statistics/04_PCA/a_script/04_pca.R` |

## Method

- `prcomp` on the normalised full proteome (centred) and on the six phenotypes (scaled).
- PERMANOVA with sv1 as the first sequential term, `adonis2(dist ~ sv1 + sex * treatment)` on the unadjusted values, same permutations and seed. Testing after `removeBatchEffect` would count 16 residual df where sv1 has used one, and limma's help says that output is not for linear modelling.
- Kept in `pca.rds` and drawn by no figure: the proteome again after `limma::removeBatchEffect(covariates = sv1, design = ~0 + group)`, each component's sign matched to the one before, with envfit.
- Median |Spearman ρ| across proteins with sv1, run depth, the MitoCarta and haemoglobin shares and the contractile and SR membrane scores, before and after removing sv1; chance is the median against a permuted covariate (200 permutations).
- `vegan::adonis2` (Euclidean, 999 permutations, sequential terms: sex, treatment, treatment × sex); `betadisper` by group; `envfit` of the MitoCarta share on PC1 and PC2.
- R² of sex, treatment, interaction, MitoCarta share and run depth on PC1 to PC4; each technical variable tested against treatment × sex.

## Results

- Proteome: sex R² 0.39 (p 0.001), treatment 0.04 (p 0.29), interaction 0.04 (p 0.24); dispersion alike (p 0.49). The MitoCarta share fits PC1 and PC2 with R² 0.91.
- Phenotypes: sex R² 0.18 (p 0.002), treatment 0.11 (p 0.014), interaction 0.07 (p 0.095).
- Every technical variable differs by sex (p ≤ 0.002) and none by treatment or interaction (p ≥ 0.099).
- sv1 fitted first: sv1 R² 0.22 (p 0.001), then sex 0.31 (p 0.001), treatment 0.04 (p 0.19), interaction 0.03 (p 0.23), 15 residual df. The conclusion is the one without sv1: sex dominates and treatment does not reach p 0.05.
- After removing sv1 (not drawn), PC1 holds 43% of the variance before and after, and the MitoCarta share still fits PC1 and PC2 with R² 0.90.
- Median |ρ| with sv1 falls from 0.34 to 0.16 and with run depth from 0.47 to 0.39 (chance 0.15); MitoCarta share (0.51), contractile score (0.42), SR membrane (0.36 to 0.34) and haemoglobin (0.27) barely move.
- Sex and pellet composition coincide on PC1, so this step cannot separate them.
