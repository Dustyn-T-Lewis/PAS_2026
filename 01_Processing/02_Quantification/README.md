# 02_Quantification

Rolls precursors up to proteins with limpa's detection probability curve, so every protein has a value and a standard error in every mouse. Adds MitoCarta annotation and normalises the full proteome and the mitochondrial universe separately.

| | |
|---|---|
| Reads | `01_Processing/01_Filtering/c_data/precursors_filtered.rds`, `00_Setup/Input/references/mouse_mitocarta_3.0.xls` |
| Writes | `c_data/02_quantification.xlsx`, `c_data/proteins.rds`, `c_data/dpcquant_slope_0.7.rds` (checkpoint), `b_reports/02_quantification.pdf` |
| Run | `Rscript 01_Processing/02_Quantification/a_script/02_quantification.R`; loads the checkpoint; delete it to refit (about 2.5 min). |

## Method

- `limpa::dpcQuant(dpc.slope = 0.7)`, then `filterByDetection(n.samples = 5)`. The fitted slopes (`dpcCN()` 0.476, `dpcON()` 0.349) fall below the 0.7 to 1 limpa calls typical, so the preset 0.7 is used.
- MitoCarta 3.0 matched on symbol or UniProt accession, since symbol alone misses renamed genes such as `Atp5f1a`.
- Normalisation: the full proteome is used as quantified from DIA-NN's normalised precursor quantities, as limpa's workflow does. The MitoCarta universe is median-centred on its own proteins, so its results do not depend on how much non-mitochondrial protein each pellet carried. 05_Sensitivity refits the proteins after median, quantile and cyclic loess normalisation.

## Results

- 1,962 proteins in 20 mice, 595 in MitoCarta.
- MitoCarta proteins carry 45 to 52% of signal in female pellets and 52 to 61% in male pellets (Welch sex p = 1.9e-08). Within each sex the share does not differ by treatment (02_Composition: female p = 0.23, male p = 0.74), so a within-sex PAS contrast compares pellets of similar enrichment; a male against female comparison partly reflects enrichment.
