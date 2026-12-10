# 05_Sensitivity

Tests how much the protein results depend on choices made once. The baseline is 01_Fit's full-proteome result; each variant changes one choice and refits the three comparison contrasts as 01_Fit does. Models B and C also rerun fgsea, so each shown set's FDR can be read under models A, B and C.

| | |
|---|---|
| Reads | `01_Processing/01_Filtering/c_data/precursors_filtered.rds`, `01_Processing/02_Quantification/c_data/proteins.rds`, `01_Processing/03_Design/c_data/design.rds`, `01_Processing/04_Gene_Sets/c_data/gene_sets.rds`, `02_Statistics/01_Fit/c_data/fit.rds`, `02_Statistics/02_Composition/c_data/composition.rds`, `02_Statistics/03_Enrichment/c_data/enrichment.rds` |
| Writes | `c_data/05_sensitivity.xlsx`, `c_data/sensitivity.rds`, `c_data/dpcquant_slope_0.5.rds`, `c_data/dpcquant_slope_1.rds`, `b_reports/05_sensitivity.pdf` |
| Run | `Rscript 02_Statistics/05_Sensitivity/a_script/05_sensitivity.R` |

`sensitivity.rds` also keeps, for the models that change the covariates (baseline, no adjustment, run depth instead of sv1, the MitoCarta share added, models B and C), each design's terms, columns, rank and residual df (`model_designs`) and every full-proteome protein's log2 FC, standard error, p and FDR under each (`covariate_proteins`). Supplementary Figure 1M and N draw them; Supplementary Table 1 summarises them.

## Method

| Variant | Change from baseline |
|---|---|
| slope 0.5, slope 1.0 | limpa detection-curve slope instead of 0.7 (same 1,962 proteins; baseline surrogate variable kept) |
| run depth instead of sv1 | measured log2 run depth as the covariate |
| no adjustment | no covariate |
| no sample weights | `dpcDE(sample.weights = FALSE)` |
| without PAS_M1 | the re-injected male PAS run removed |
| pellet share covariate | pellet MitoCarta share added to the design |
| model B | group means, run depth, MitoCarta share and contractile share, no sv1 (covariates z-scored) |
| model C | the baseline design plus MitoCarta share and contractile share (z-scored) |

- Models B and C are fitted in both universes and run through the same fgsea as 03_Enrichment (`fgsea_of()`, nPermSimple 10000, without the shown step); model A's fgsea is 03_Enrichment's. `set_fdr` gives each set 03_Enrichment shows its FDR under A, B and C.
- The rows "run depth instead of sv1" and "no adjustment" are the check on using one surrogate variable (03_Design).
- Per variant and contrast: proteins at p ≤ 0.05, FDR ≤ 0.10 and FDR ≤ 0.05, and how many of the baseline's 50 smallest p stay among the variant's 50 smallest. Every baseline protein at FDR ≤ 0.10 is followed across variants.

## Results

- Cops3, Dusp3 and Cops8 stay at FDR ≤ 0.10 under all nine variants, and at FDR ≤ 0.05 under five, six and seven.
- None of the four male proteins at baseline FDR ≤ 0.10 (Cd34, Cd36, Nufip2, Slc2a4) holds under every variant; Slc2a4 holds under one (FDR ≤ 0.10).
- Only models B and C give an interaction protein at FDR ≤ 0.10 (one each). No baseline protein changes sign.
- Counts at p ≤ 0.05 move little except in males without adjustment (135) or sample weights (132), against 193 at baseline.
- Models B and C, proteins at FDR ≤ 0.05: female 3 and 2 (baseline 3), male 4 and 13 (baseline 0), interaction 0 and 0.
- Shown sets (both universes) losing FDR ≤ 0.05 under B or C: 19 of 35 female, 4 of 30 male, 19 of 32 interaction.
