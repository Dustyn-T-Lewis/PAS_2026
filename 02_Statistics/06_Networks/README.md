# 06_Networks

Checks whether the proteins PAS changes sit in the same complexes. It describes how the 01_Fit results are arranged and tests no PAS effect again.

| | |
|---|---|
| Reads | `02_Statistics/01_Fit/c_data/fit.rds`, `01_Processing/04_Gene_Sets/c_data/gene_sets.rds`, `00_Setup/Input/references/string_v12/` (protein info, aliases and physical links) |
| Writes | `c_data/06_networks.xlsx`, `c_data/networks.rds`, `b_reports/06_networks.pdf` |
| Run | `Rscript 02_Statistics/06_Networks/a_script/06_networks.R` |

## Method

- **Complexes.** The CORUM complexes whose mouse-level score (singscore, limma, 01_Fit) differs at p ≤ 0.05 in a comparison contrast. CORUM lists one assembly many times, so complexes are taken strongest first, and one sharing half the smaller one's measured members with a complex already kept is folded into it (`fold_overlapping()`). Each member protein carries `seen`: detected in at least 3 of that sex's ten pellets.
- **Networks.** Per sex, the proteins at p ≤ 0.05 joined by STRING v12 physical links at combined score ≥ 700. Genes are matched to STRING proteins through STRING's alias table (`STRINGdb::map`, read from the local files), and a gene measured as several protein groups is represented by the most abundant. Connected groups of three or more proteins are kept.
- **Group titles.** Each group is titled with the GO cellular component that the most of its proteins share, at least two, ranked by `fgsea::fora` against the detected proteins. The titles carry no p value.
- **Link density.** Links among the changed proteins against 2,000 draws of as many detected proteins matched on their number of links (`degree_matched_links()`, ten bins, seeded), for all, higher and lower proteins. The detected proteome holds many ribosomal and respiratory-chain hubs, so unmatched draws would overstate the clustering.

The draws shuffle proteins with the mice held fixed. Proteins of one complex rise and fall together, so their p values are optimistic, and proteins that bind share annotations by construction.

## Results

- 21 complexes pass, 10 after folding. Two hold at FDR ≤ 0.05 within CORUM in females, both lower with PAS: the DDB2-COP9 signalosome and the 26S proteasome with PA28. The DDB2-COP9 complex also passes for treatment × sex, but none of its members was detected in 3 or more of the ten male pellets, so its male value is limpa's estimate for proteins mostly not observed. None holds at FDR ≤ 0.05 in males.
- STRING maps 1,916 of the 1,931 detected genes, with 6,743 physical links among them.
- Females: the 92 lower proteins share 26 links against 6.8 expected (p 0.0005); the 80 higher share 2 against 3.0 (p 0.80). Six groups: COP9 signalosome with Hsp90 co-chaperones, proteasome, NLS-dependent nuclear import (importins), cytoplasmic dynein, nuclear speck, and Ilk, Itga7 and Tln1 (titled centrosome).
- Males: the 115 lower proteins share 40 links against 15.4 (p 0.0005); the 70 higher share 10 against 1.5 (p 0.0005). Eight groups: VCP-NPL4-UFD1 with ribosomal proteins, junctional sarcoplasmic reticulum, F-actin capping, low-density lipoprotein particle, intermediate filaments, dystrophin-associated glycoprotein complex, troponin, and striated muscle thin filament.
