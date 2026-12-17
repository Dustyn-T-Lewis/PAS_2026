# 01_Fit

Fits every model the later steps read, once on all 20 mice: protein, score and module contrasts (PAS against vehicle in females, in males, and treatment × sex), phenotype effects and phenotype associations.

| | |
|---|---|
| Reads | `01_Processing/02_Quantification/c_data/proteins.rds`, `01_Processing/03_Design/c_data/design.rds`, `01_Processing/04_Gene_Sets/c_data/gene_sets.rds`, `01_Processing/05_Scores/c_data/scores.rds`, `01_Processing/06_Modules/c_data/modules.rds`, `00_Setup/Input/phenotypes.xlsx` |
| Writes | `c_data/01_fit.xlsx`, `c_data/fit.rds`, `b_reports/01_fit.pdf` |
| Run | `Rscript 02_Statistics/01_Fit/a_script/01_fit.R` |

## Method

- Proteins: `limpa::dpcDE(sample.weights = TRUE)` per universe on the design. Each contrast is refitted as the first coefficient of an equivalent design (`limma::contrastAsCoef()`) and moderated with `eBayes()`, because `contrasts.fit()` is not exact under limpa's per-protein weights. BH within universe and contrast; Π beside each row.
- Every protein row carries `detected_VEH_F`, `detected_PAS_F`, `detected_VEH_M` and `detected_PAS_M`: the mice in each group with an observed precursor. The other values are limpa's inference, so a protein never detected in a group still has a fold change there.
- Set scores: limma with `eBayes()` on the same design. Score FDR is BH within universe, collection and contrast, the family fgsea uses.
- Each score row carries `members`, the set's genes measured in its universe.
- `contrast_summary`: per level, universe and contrast, the share of true effects, `1 - limma::propTrueNull()` of the p-values, given at least 100 tests.
- Phenotype effects: % change of PAS against the same sex's vehicle, Welch t on log values. Interaction: `lm(log(value) ~ treatment * sex)`.
- Phenotype associations: each feature regressed on one z-scored phenotype within one sex, with the main design (four group means and one sv1 slope) fitted, so it asks for co-movement among mice given the same treatment.
- Module eigengenes (`01_Processing/06_Modules`): the same contrasts and associations by least squares, ordinary t on the residual df without `eBayes()`; BH over the modules within each contrast, or phenotype and sex.
- Every limma table carries `r_equiv = t / sqrt(t^2 + df)`, so contrasts and associations share one colour scale in the figures.
- `sex_agreement`: Pearson and Spearman correlation of the female and male PAS log2 fold changes over all proteins, as description. Proteins are correlated, so no interval or p is attached.
- `r_veh` and `r_pas` are blank where a protein was never detected in that group: its five values there are equal, so the correlation is undefined.

## Results

- Full proteome (1,962 tests), at p ≤ 0.05 / Π ≤ 0.05 / FDR ≤ 0.05: female 177 / 107 / 3 (Cops3, Cops8, Dusp3, all down); male 193 / 106 / 0; interaction 162 / 142 / 0.
- Of the Π ≤ 0.05 proteins, 1 of 107 female, 8 of 106 male and 40 of 142 interaction proteins were never detected in at least one group of their contrast (33 of the 40 in PAS males), so the value there is limpa's estimate.
- Phenotype effects in females: capillary density +138% (p 0.005), CSA +22% (p 0.002), satellite cells +47% (p 0.009). None in males. Interaction only for capillary density (p 0.014).
- Protein-trait associations at FDR ≤ 0.05: 16 in the full proteome and 5 in MitoCarta; 14 of the 16 full-proteome ones are in females, 7 of those with soleus octanoylcarnitine conductance.
- Female and male PAS log2 fold changes correlate near zero (Pearson r = 0.01, Spearman ρ = 0.03). With few proteins changed in either sex this is expected and does not show that the sexes respond differently.
- Module eigengenes: none of the 15 modules reaches p ≤ 0.05 in any comparison contrast; 3 of 180 phenotype associations reach p ≤ 0.05, none FDR ≤ 0.05 (smallest 0.07).
