# 05_Sensitivity

Tests how much the protein results depend on choices made once. The baseline is 01_Fit's full-proteome result; each variant changes one choice and refits the three comparison contrasts as 01_Fit does. The composition model also reruns fgsea, so each shown set's FDR can be read under the main and the composition model.

| | |
|---|---|
| Reads | `01_Processing/01_Filtering/c_data/precursors_filtered.rds`, `01_Processing/02_Quantification/c_data/proteins.rds`, `01_Processing/03_Design/c_data/design.rds`, `01_Processing/04_Gene_Sets/c_data/gene_sets.rds`, `02_Statistics/01_Fit/c_data/fit.rds`, `02_Statistics/02_Composition/c_data/composition.rds`, `02_Statistics/03_Enrichment/c_data/enrichment.rds` |
| Writes | `c_data/05_sensitivity.xlsx`, `c_data/sensitivity.rds`, `c_data/dpcquant_slope_*.rds` (cached refits), `b_reports/05_sensitivity.pdf` |
| Run | `Rscript 02_Statistics/05_Sensitivity/a_script/05_sensitivity.R` |

## Method

| Variant | Change from baseline |
|---|---|
| slope 0.5, slope 1.0 | limpa detection-curve slope instead of 0.7 (same 1,962 proteins) |
| median, quantile, cyclic loess normalisation | `limma::normalizeBetweenArrays` (median centring written out) on top of DIA-NN's normalisation |
| run depth instead of sv1 | measured log2 run depth as the covariate |
| no adjustment | the four group means alone |
| no sample weights | `dpcDE(sample.weights = FALSE)` |
| without M PAS mouse 1 | the re-injected male PAS run removed |
| MitoCarta share added | the pellet's MitoCarta share added to the main design |
| composition shares added | the pellet's MitoCarta and contractile shares added to the main design (the composition model) |

- Per variant and contrast: proteins at p ≤ 0.05, FDR ≤ 0.10 and FDR ≤ 0.05, and how many of the baseline's 50 smallest p stay among the variant's 50 smallest (`counts`). Every baseline protein at FDR ≤ 0.10 is followed across variants (`named`).
- `models`: for the variants that change the covariates, the covariates, residual df, and per contrast the median standard error of log2 fold change and its Spearman correlation with the baseline. S1 Figure M draws it.
- The composition model is fitted in both universes and run through the same fgsea as 03_Enrichment (`fgsea_of()`); `model_fgsea` holds every set under the main and the composition model.
- The rows "run depth instead of sv1" and "no adjustment" check the choice of one surrogate variable (03_Design).

## Results

- Cops3, Cops8 and Dusp3 stay at FDR ≤ 0.10 under all 11 variants, and at FDR ≤ 0.05 under 8, 9 and 9.
- None of the four male proteins at baseline FDR ≤ 0.10 (Cd34, Cd36, Nufip2, Slc2a4) holds under every variant; Cd34 and Nufip2 hold under 6 of 11.
- Female proteins at FDR ≤ 0.05 rise to 10, 13 and 8 under median, quantile and cyclic loess normalisation (baseline 3); males stay at 0.
- The composition model gives 13 male proteins at FDR ≤ 0.05 (baseline 0) and 2 female (baseline 3). No baseline protein at FDR ≤ 0.10 changes sign under any variant.
- Counts at p ≤ 0.05 move little except in males without adjustment (135) or sample weights (132), against 193 at baseline.
- Shown sets (both universes) that lose FDR ≤ 0.05 under the composition model: 13 of 35 female, 3 of 30 male, 14 of 32 interaction.
