::: {custom-style="Legend"}
**Sex-specific skeletal muscle proteome responses to pipecolic acid plus succinate in mice with hindlimb ischaemia**
:::

# METHODS

## Animals, treatment and tissue

Proteomics was run on gastrocnemius from 20 mice with a ligated femoral artery, five per sex and treatment, given pipecolic acid plus succinate (PAS) or vehicle (VEH). PAS was previously reported to attenuate immobilisation atrophy in adult female mice (Burke, Valentino et al. 2026). One mitochondria-enriched pellet was prepared from each muscle. Fibre cross-sectional area (CSA), capillary density, satellite cells per fibre and three respiratory conductances (soleus with pyruvate, plantaris with pyruvate, soleus with octanoylcarnitine) were measured in the same mice and enter this analysis only as traits against which the proteome is tested.

## Mass spectrometry and database search

Samples were acquired by data-independent acquisition and searched together in DIA-NN (Demichev, Messner et al. 2020). One run that identified 703 protein groups, against a median of 1,430, was re-injected, and the re-injection replaced it, giving one run per mouse.

## Precursor filtering and protein quantification

Precursors were read with limpa (Li, Cobbold et al. 2025) at q ≤ 0.01 for the precursor, library precursor and library protein-group q-values. Precursors missing in every run, contaminant-only groups, peptides shared between protein groups, compound protein groups, and keratin, immunoglobulin and haemoglobin groups were removed in that order. Protein abundances were estimated from the remaining precursors with limpa's detection-probability curve (dpcQuant, slope 0.7), which models missing values instead of imputing them and returns a standard error for each protein in each mouse. Proteins detected in fewer than five mice were dropped.

Two universes were analysed: the full proteome, and the proteins in MitoCarta 3.0 (Rath, Sharma et al. 2021), matched on gene symbol or UniProt accession. For each universe, no normalisation, median centring, quantile and cyclic loess normalisation were scored on within-group spread before any contrast was examined. Only the first two keep limpa's standard errors valid, and the one with the lower pooled median absolute deviation was used: no normalisation for the full proteome and median centring for MitoCarta.

## Statistical model

All analyses were run in R 4.6.0. One linear model was fitted to all 20 mice with limpa (dpcDE, sample weights) and limma (Ritchie, Phipson et al. 2015): four group means and one surrogate variable (sva; Leek and Storey 2007), which tracked run depth (r = 0.85 with log2 precursors identified) and did not differ by treatment. Three contrasts answer the study's questions: PAS against VEH in females, PAS against VEH in males, and the treatment-by-sex interaction (the female PAS effect minus the male). Because limpa's precision weights differ by protein, each contrast was refitted as a coefficient of an equivalent design (contrastAsCoef) before empirical Bayes moderation, so its standard error is exact.

P-values were adjusted by the Benjamini-Hochberg method (Benjamini and Hochberg 1995) within universe and contrast. Results are reported in two tiers. The first is a false discovery rate (FDR) of 0.05 or below. The second is nominal, p ≤ 0.05 without adjustment, reported with the count expected by chance and treated as exploratory. Nominal proteins are ranked by Π = p^|log2 fold change| (Xiao, Hsiao et al. 2014), which rewards large changes and controls no error rate. Each protein table records the mice per group in which the protein was detected, since limpa returns an estimate for a protein never observed in a group.

## Gene set analysis

Gene sets were GO biological process, Reactome, Hallmark (Liberzon, Birger et al. 2015) and KEGG (MSigDB 2026.1, mouse orthologs) for the full proteome and MitoCarta pathways for the mitochondrial universe, each tested when 15 to 500 of its genes were detected (10 to 500 for MitoCarta). Proteins were ranked by moderated t, one protein per gene, and tested with fgsea (Korotkevich, Sukhov et al. 2021) at 10,000 permutations, adjusted within contrast and collection. Redundant sets were removed with fgsea's collapsePathways: among the sets at FDR ≤ 0.05 in a test, taken in order of p, a set is kept only if it stays enriched (p ≤ 0.05) after conditioning on each more significant set. The sets kept are called distinct below.

fgsea permutes genes, so its FDR is too small when the proteins of a set are correlated. Each set was therefore also scored per mouse with singscore (Foroutan, Bhuva et al. 2018) and the score tested across mice with limma, a test that permutes no genes.

## Pellet composition and sensitivity analyses

Mitochondrial enrichment differed between pellets, so each pellet was described by its MitoCarta share of signal, its contractile-protein share and a contractile muscle fibre score (GO cellular component). Every pathway reported carries the correlation between its leading-edge proteins and the contractile score across mice, group means removed (fibre r). The protein model was refitted under nine variants: detection slope 0.5 and 1.0, measured run depth in place of the surrogate variable, no covariate, no sample weights, the re-injected run removed, the MitoCarta share added, and two models that adjust for pellet composition (model B: run depth, MitoCarta share and contractile share; model C: the main model plus both shares). The gene set analysis was repeated under models B and C.

## Associations with traits

Each protein was regressed on each z-scored trait within one sex, with the group means and the surrogate variable fitted, so an association means co-movement among mice of one sex given the same treatment. Pathways were tested with fgsea on the association t. An association describes covariation across ten mice per sex and says nothing about what PAS did.

## Protein complexes and networks

Two analyses asked whether the proteins PAS changed belong to the same assemblies. First, CORUM 5.3 complexes (Steinkamp, Tsitsiridis et al. 2025) with at least five measured members were scored per mouse with singscore and tested with limma, as for the gene sets. CORUM lists one assembly under several entries, so complexes at p ≤ 0.05 in any contrast were taken in order of p, and a complex sharing at least half the measured members of the smaller one with a complex already kept was folded into it. Second, within each sex the proteins at p ≤ 0.05 were joined by STRING v12 physical interactions (Szklarczyk, Kirsch et al. 2023) at a combined score ≥ 700, among the detected proteins STRING maps by gene symbol. The number of links among the changed proteins was compared with 2,000 random draws of as many detected proteins matched on their number of links (ten bins), separately for proteins higher and lower with PAS. Linked groups of three or more proteins were split into modules by Louvain clustering (Blondel, Guillaume et al. 2008), and each module was tested for over-representation of GO biological process sets against the detected proteins (fgsea's fora, adjusted within sex) and named by its strongest set. The random draws and the over-representation test shuffle proteins, not mice. They describe how the changed proteins are arranged and add no evidence that PAS changed them.

## Multivariate structure and exploratory analyses

Principal component analysis and PERMANOVA (Anderson 2001; vegan, Euclidean distance, 999 permutations) described the full proteome. Co-abundance modules (WGCNA; Langfelder and Horvath 2008) were examined as an exploratory analysis and are not reported as findings. The version of every R package is recorded in the project's renv lockfile, and the seed was 20260910 for every stochastic step.

# RESULTS

## Proteome overview

Of 26,310 precursors in 2,309 protein groups passing the q-value filters, 21,600 in 2,094 groups remained after filtering, and 1,962 proteins met the detection threshold, 595 of them in MitoCarta (S1 Figure A to D). Sex explained 39% of proteome variance (PERMANOVA p = 0.001), treatment 4% (p = 0.29) and their interaction 4% (p = 0.24) (S1 Figure E, F). MitoCarta proteins carried 45 to 52% of signal in female pellets and 52 to 61% in male pellets (p = 1.9 × 10⁻⁸) with no difference by treatment (p = 0.83). Sex and pellet composition therefore coincide, and the comparisons below are PAS against VEH within a sex.

## Protein-level response to PAS

Three proteins passed FDR ≤ 0.05, all lower with PAS in females: the COP9 signalosome subunits Cops8 (log2 fold change −2.08, FDR 0.025) and Cops3 (−1.25, FDR 0.022), and the dual-specificity phosphatase Dusp3 (−1.39, FDR 0.022). No protein passed FDR ≤ 0.05 in males (smallest FDR 0.094) or for the interaction (smallest 0.21). All three stayed at FDR ≤ 0.10 under every sensitivity variant, and none changed sign (S1 Figure K, L). Changing the covariates of the model moved individual fold changes but not the overall pattern (S1 Figure M, N). Against the baseline, Spearman correlations of fold change ranged from 0.75 to 0.96 in females and 0.81 to 0.99 in males across the five alternative models. Dropping sv1 raised the median standard error in every contrast (females 0.34 against 0.31 log2 units; males 0.33 against 0.25; S1 Table). Model C, which adds both pellet shares to the baseline, gave 13 male proteins at FDR ≤ 0.05 where the baseline gave none, so the male protein results depend on how pellet composition is modelled.

At FDR ≤ 0.10 there were 18 proteins in females and 4 in males. The female proteins were 14 lower with PAS (Cops3, Cops8, Dusp3, Mapk12, Appl1, Ugp2, Hook3, Ppp2r5e, Cand2, Prkar1a, Ipo5, Cul5, Sugt1, Mgll) and 4 higher (Dbi, Arl6ip5, Plbd2, Dynll2). The four male proteins were all lower (Cd36, Cd34, Nufip2, Slc2a4), and none held under every variant.

The nominal tier was larger: 177 proteins in females (82 up, 95 down), 193 in males (74 up, 119 down) and 162 for the interaction, against 98 expected by chance in each (S1 Figure H). The share of true effects estimated from the p-value distributions was 7.9% in females, 2.8% in males and 9.7% for the interaction.

Ranked by Π, the female list was led by the proteins above together with Sik3 and Atox1. The male list was led by lower neurofilament and peripherin (Nefl, Prph), lower myosin-binding proteins (Mybpc1, Mybph), lower Cd34 and Slc2a4, and higher S100a9. The interaction list was led by contractile proteins (Mybph, Tpm1, Tmod4, Tnni2, Acta1, Tnnc2, Tnnt3), each with a more positive PAS effect in females than in males (S1 Figure I). Forty of the 142 interaction proteins at Π ≤ 0.05 were never detected in at least one of the four groups, 33 of them in PAS males, so those estimates rest on limpa's model.

The two sexes shared little. Eleven proteins reached p ≤ 0.05 in both, against 17 expected if the lists were independent; ten of the eleven changed in the same direction (Phkb, Phka1, Tom1l2, Cdc37 and Cul5 down; Lnpk, Atp2a1, Rtn4, Pdlim5 and Hhatl up). Across all 1,962 proteins the female and male fold changes were uncorrelated (r = 0.01) (S1 Figure J).

## Pathways shifted by PAS

In females, 190 of 1,502 sets passed FDR ≤ 0.05, 167 of them lower with PAS, and 374 reached nominal p ≤ 0.05. In males 98 passed (76 lower) and 252 were nominal; for the interaction 104 passed and 269 were nominal. Of these, 33, 30 and 27 were distinct (Figure 1A). Every fgsea call agreed in direction with its singscore test, but the singscore test, which permutes no genes, supported them unevenly: 140 of the 190 female sets reached p ≤ 0.05 and 106 reached FDR ≤ 0.05, against 37 and 0 of the 98 male sets and 76 and 1 of the 104 interaction sets.

In females the leading sets were lower with PAS: antigen processing by the proteasome (NES −2.44, FDR 2 × 10⁻⁵), cell cycle (−2.20), protein modification (−2.09) and phosphorylation (−2.08). Their leading edges share proteasome subunits, ubiquitin-conjugating enzymes, the COP9 signalosome and its cullin partners (Psma5, Psmc2, Ube2k, Ube2m, Ube2n, Cops3, Cops8, Cand1, Cand2, Cul5) (S1 Figure S). Myogenesis rose (NES 2.01) but tracked the contractile score (fibre r = 0.97) and lost significance under models B and C (FDR 0.87).

In males the leading sets were also lower with PAS: cytoskeleton organisation (NES −2.12, FDR 2 × 10⁻⁹), actin filament organisation (−2.23), plasma membrane organisation (−2.11) and cell adhesion (−1.79). Endoplasmic reticulum organisation rose (NES 2.46, FDR 5 × 10⁻⁶; Rtn4, Reep1, Emc1, Emc7, Jagn1). All five held under models B and C.

For the interaction, detoxification of reactive oxygen species was higher in females relative to males (NES 2.15, FDR 0.003; Prdx5, Prdx6, Sod1, Gpx1, Txnrd2), as was the MitoCarta set for ROS and glutathione metabolism (NES 2.00, FDR 0.007). Striated muscle contraction gave the strongest interaction (NES 2.48) but tracked the contractile score (fibre r = 0.94).

Modelling pellet composition removed many calls: counting MitoCarta sets, 19 of 35 distinct female sets, 4 of 30 male sets and 19 of 32 interaction sets lost FDR ≤ 0.05 under model B or C (S1 Figure O, P). Figure 1 draws 36 of these sets: the five with the smallest FDR in each direction for each contrast, a set passed over when two thirds of its leading-edge proteins are those of a stronger set in the same block, and six MitoCarta sets. The mouse-level test supported 16 of the 36 at p ≤ 0.05: six of ten female rows, three of ten male rows, five of ten interaction rows and two of six MitoCarta rows. S1 Figure S draws every leading-edge protein of all 36 rows.

Three further results sit in the nominal tier or in side lists. GO Slim compartments placed endoplasmic reticulum proteins higher with PAS in both sexes (NES 1.77 and 1.75, both FDR < 10⁻⁵) and cytoskeleton proteins lower in males (NES −1.93) (S1 Figure Q). Among sets named from the literature, proteasome-mediated protein catabolism was lower in females (NES −2.35), and striated muscle contraction moved in opposite directions (females 2.08, males −2.03) (S1 Figure R). MitoCarta lysine metabolism, the pathway that handles pipecolate, was nominally higher in females (NES 1.55, p = 0.047, list FDR 0.13). The sets just outside FDR 0.05 repeated the themes inside it: regulation of protein catabolism and cellular oxidant detoxification in females, regulation of actomyosin structure and the response to TGF-β in males.

::: {custom-style="Figure Placeholder"}
INSERT FIGURE 1 HERE
:::

::: {custom-style="Legend"}
**Figure 1.** Pathways shifted by PAS. (A) Gene set enrichment (fgsea) on the moderated t of each contrast: Female, PAS against VEH in females; Male, the same in males; Treatment × sex, the female PAS effect minus the male. For each contrast, the rows are the five sets with the smallest FDR in each direction among its distinct sets at FDR ≤ 0.05 (those fgsea collapsePathways keeps), sorted by NES; a set is passed over when two thirds of its leading-edge proteins belong to a stronger row of the same block. The last block holds six MitoCarta sets, tested among the MitoCarta proteins and grouped by the contrast that chose them. Every row is drawn in all three contrasts, and a box marks the contrast that chose it. (B) Pathways that track the traits: fgsea on the protein-trait association t within each sex, with group means and sv1 fitted. For each trait, the 3 sets with the smallest FDR that rise with it and the 3 that fall, over both sexes, chosen as in A and excluding sets already in A; a box marks the trait and sex that chose each row. An association is co-movement among mice of the same group and does not show an effect of PAS. In A and B, fill is the normalised enrichment score (NES), dot area is −log10 FDR, a black ring marks FDR ≤ 0.05, and the coloured square gives the set's database. The bars under each grid count the distinct sets at FDR ≤ 0.05 in each column, up above zero and down below, by database, on one scale. Trait codes: CSA, fibre cross-sectional area; Capillaries, capillary density; Sat. cells, satellite cells per fibre; Sol. pyr and Pla. pyr, soleus and plantaris conductance with pyruvate; Sol. oct, soleus conductance with octanoylcarnitine. n = 5 mice per sex and treatment. Source data are provided in S1 Table.
:::

## Pellet composition

No share of signal changed with PAS in either sex (p ≥ 0.19). Two composition scores moved nominally: the sarcoplasmic reticulum membrane score rose in females (+0.60, 95% CI 0.23 to 0.97, p = 0.007), and the contractile muscle fibre score fell in males (−0.38, 95% CI −0.75 to −0.002, p = 0.049) (S1 Figure G).

## Proteins and pathways that track the traits

Five protein-trait associations passed FDR ≤ 0.05 out of 12 trait-by-sex screens: Cpa3 and Actg1 with soleus octanoylcarnitine conductance in females (both negative), Fabp4 and Tubb2a with plantaris pyruvate conductance in males (both positive), and Ufl1 with soleus pyruvate conductance in males (negative). Nominal associations numbered 47 to 169 per screen, against 98 expected by chance; nine of the twelve screens exceeded that number.

Pathway associations were far more numerous: 23 to 289 sets at FDR ≤ 0.05 per screen, 770 in females and 674 in males in total (Figure 1B). In both sexes, mice with larger fibres had higher oxidative phosphorylation and respiratory electron transport proteins (females NES 1.98, males 2.04), and in females higher ribosomal proteins (NES 2.15). In females, capillary density rose with proteins of SRP-dependent membrane targeting (NES 2.64) and fell with myofibril assembly (NES −2.76; fibre r = 0.93). The singscore test supported few of these calls: 1 of 118 for female capillary density, 1 of 74 for female CSA and 29 of 289 for male capillary density reached p ≤ 0.05, against 142 of 198 for female soleus octanoylcarnitine conductance.

## Proteins behind the pathway calls

S1 Figure S shows every leading-edge protein of the 36 Figure 1A rows in every mouse. The female rows are carried by proteins lower in four or five PAS females (Cops3, Cops8, Cand1, Cand2, Dusp3, Cul5, Cdc37). Several of these proteins were not detected in most male pellets, so their sex comparison is uninformative. The male cytoskeleton rows are carried by Mybpc1, Mybph, Tpm1, Tnnt3, Nefl, Nefm and Prph, several of which correlate with the contractile score as single proteins even where the set does not. The interaction rows for ROS detoxification show small, consistent increases in PAS females without a matching change in males.

## Protein complexes and networks

The pathway rows repeat the same proteins (S1 Figure S), so we asked which assemblies those proteins belong to (Figure 2). Twenty-one CORUM complexes differed at the mouse level in at least one contrast (p ≤ 0.05), ten after folding repeated entries. Three passed FDR ≤ 0.05, all lower in PAS females: a CUL4-DDB2 complex that contains the COP9 signalosome (FDR = 0.0001), the 26S proteasome (FDR = 0.019) and MITRAC, the complex IV assembly intermediate (FDR = 0.028). The first two differ in kind. Three of the six measured members of the signalosome complex reached p ≤ 0.05 alone, each with a log2 fold change beyond −1 (Cops8, Cops3, Gps1), while nearly all 19 proteasome subunits fell slightly and only three reached p ≤ 0.05 alone (S2 Figure). The signalosome complex also passed FDR for the treatment-by-sex interaction (FDR = 0.011), but each of its six members was detected in at most one of the ten male pellets, so the male side of that comparison rests on model-based estimates and the interaction is not interpreted. No complex passed FDR in males; the dystrophin-sarcoglycan and ZFAND2B-VCP complexes were lower at p ≤ 0.05.

Physical interaction networks gave the same picture from a different starting point. STRING mapped 1,864 of the 1,931 detected genes. In females, the 90 proteins lower with PAS shared 26 physical links where 7 were expected from degree-matched draws (p = 0.0005), and the 79 higher proteins shared 2 where 3 were expected (p = 0.80; S2 Table). The linked proteins formed six modules: the COP9 signalosome with Hsp90 and its co-chaperones Cdc37 and Sugt1, the proteasome, importins, dynein, integrin adhesion and RNA-binding proteins (Figure 2B). In males, the 113 lower proteins shared 43 links where 14 were expected and the 71 higher proteins 11 where 1 was expected (both p = 0.0005). Seven male modules were lower (spectrin-ankyrin skeleton, neurofilaments, troponin, thin filament, dystrophin complex, lipid uptake around Cd36, and VCP-Ufd1-Npl4 with ribosomal proteins) and one was higher, the calcium release unit of the sarcoplasmic reticulum (Ryr1, Casq2, Trdn, Jph2, Hrc, Atp2a1; Figure 2C). No module was shared between the sexes. Each module's strongest GO biological process set passed FDR ≤ 0.05 and names it in Figure 2, which confirms that the modules are coherent assemblies and does not test PAS again.

::: {custom-style="Figure Placeholder"}
INSERT FIGURE 2 HERE
:::

::: {custom-style="Legend"}
**Figure 2.** Protein complexes and networks. (A) The 10 CORUM complexes whose mouse-level score (singscore, tested with limma) differs in a contrast at p ≤ 0.05; a complex sharing half its measured members with a stronger one is folded into it, and (n) gives the measured members. Bars show the difference in the complex's score with its 95% confidence interval: PAS minus VEH in females, the same in males, and the female difference minus the male (treatment × sex). *, p ≤ 0.05; **, FDR ≤ 0.05 over every scored set. Male and interaction bars are pale where fewer than half the complex's members were detected in 3 of the ten male pellets; there the male values are model estimates for proteins not observed, and the interaction is not interpreted. S2 Figure shows every protein of each complex. (B, C) Proteins at p ≤ 0.05 for PAS against VEH in females (B) and males (C), joined by STRING v12 physical links (combined score ≥ 700); STRING maps 1864 of the 1931 detected proteins. Linked groups of three or more proteins are drawn, each in its own cell, and split into modules by Louvain clustering (14 in all). Each module is named by its most over-represented GO biological process set against the detected proteins (fgsea fora, FDR ≤ 0.05 within sex). Fill is the log2 fold change and dot area is −log10 Π (p raised to the absolute log2 fold change); a ring and bold name mark protein FDR ≤ 0.1; hulls are pink where the module's mean is lower with PAS and green where higher. Subtitles compare the physical links among the proteins lower with PAS with the mean of 2,000 draws of as many detected proteins matched on their number of links. The draws and the module naming permute proteins with the mice held fixed; they show that the changed proteins cluster in complexes and add no test of the PAS effect. n = 5 mice per sex and treatment. Source data are provided in S2 Table.
:::

## Exploratory analyses

WGCNA gave 15 modules of 34 to 285 proteins. No module eigengene reached p ≤ 0.05 in any contrast, and 10 of the 15 never re-formed in subsampled rebuilds, so the modules are not interpreted.

# REFERENCES

::: {custom-style="Reference"}
Anderson, M. J. (2001). "A new method for non-parametric multivariate analysis of variance." Austral Ecol 26(1): 32–46.
:::

::: {custom-style="Reference"}
Benjamini, Y. and Y. Hochberg (1995). "Controlling the false discovery rate: a practical and powerful approach to multiple testing." J R Stat Soc Series B Stat Methodol 57(1): 289–300.
:::

::: {custom-style="Reference"}
Blondel, V. D., J.-L. Guillaume, R. Lambiotte and E. Lefebvre (2008). "Fast unfolding of communities in large networks." J Stat Mech 2008(10): P10008.
:::

::: {custom-style="Reference"}
Burke, B. I., T. R. Valentino, A. Ismaeel, S. S. El-Amouri, J. Goh, L. N. Scott, B. J. Walton, J. K. Joshi, C. R. Wood, A. Burrows-Franco, J. B. May, L. A. Johnson, M. D. Flythe, Y. Wen and J. J. McCarthy (2026). "Exercise-associated microbial metabolites prevent skeletal muscle atrophy in adult female mice." Nat Commun 17(1): 8512.
:::

::: {custom-style="Reference"}
Demichev, V., C. B. Messner, S. I. Vernardis, K. S. Lilley and M. Ralser (2020). "DIA-NN: neural networks and interference correction enable deep proteome coverage in high throughput." Nat Methods 17(1): 41–44.
:::

::: {custom-style="Reference"}
Foroutan, M., D. D. Bhuva, R. Lyu, K. Horan, J. Cursons and M. J. Davis (2018). "Single sample scoring of molecular phenotypes." BMC Bioinformatics 19(1): 404.
:::

::: {custom-style="Reference"}
Korotkevich, G., V. Sukhov, N. Budin, B. Shpak, M. N. Artyomov and A. Sergushichev (2021). "Fast gene set enrichment analysis." bioRxiv: 060012.
:::

::: {custom-style="Reference"}
Langfelder, P. and S. Horvath (2008). "WGCNA: an R package for weighted correlation network analysis." BMC Bioinformatics 9(1): 559.
:::

::: {custom-style="Reference"}
Leek, J. T. and J. D. Storey (2007). "Capturing heterogeneity in gene expression studies by surrogate variable analysis." PLoS Genet 3(9): e161.
:::

::: {custom-style="Reference"}
Li, M., S. A. Cobbold and G. K. Smyth (2025). "Quantification and differential analysis of mass spectrometry proteomics data with probabilistic recovery of information from missing values." bioRxiv: 2025.04.28.651125.
:::

::: {custom-style="Reference"}
Liberzon, A., C. Birger, H. Thorvaldsdóttir, M. Ghandi, J. P. Mesirov and P. Tamayo (2015). "The Molecular Signatures Database hallmark gene set collection." Cell Syst 1(6): 417–425.
:::

::: {custom-style="Reference"}
Rath, S., R. Sharma, R. Gupta, T. Ast, C. Chan, T. J. Durham, R. P. Goodman, Z. Grabarek, M. E. Haas, W. H. W. Hung, P. R. Joshi, A. A. Jourdain, S. H. Kim, A. V. Kotrys, S. S. Lam, J. G. McCoy, J. D. Meisel, M. Miranda, A. Panda, A. Patgiri, R. Rogers, S. Sadre, H. Shah, O. S. Skinner, T.-L. To, M. A. Walker, H. Wang, P. S. Ward, J. Wengrod, C.-C. Yuan, S. E. Calvo and V. K. Mootha (2021). "MitoCarta3.0: an updated mitochondrial proteome now with sub-organelle localization and pathway annotations." Nucleic Acids Res 49(D1): D1541–D1547.
:::

::: {custom-style="Reference"}
Ritchie, M. E., B. Phipson, D. Wu, Y. Hu, C. W. Law, W. Shi and G. K. Smyth (2015). "limma powers differential expression analyses for RNA-sequencing and microarray studies." Nucleic Acids Res 43(7): e47.
:::

::: {custom-style="Reference"}
Steinkamp, R., G. Tsitsiridis, B. Brauner, C. Montrone, G. Fobo, G. Frishman, S. Avram, T. I. Oprea and A. Ruepp (2025). "CORUM in 2024: protein complexes as drug targets." Nucleic Acids Res 53(D1): D651–D657.
:::

::: {custom-style="Reference"}
Szklarczyk, D., R. Kirsch, M. Koutrouli, K. Nastou, F. Mehryary, R. Hachilif, A. L. Gable, T. Fang, N. T. Doncheva, S. Pyysalo, P. Bork, L. J. Jensen and C. von Mering (2023). "The STRING database in 2023: protein-protein association networks and functional enrichment analyses for any sequenced genome of interest." Nucleic Acids Res 51(D1): D638–D646.
:::

::: {custom-style="Reference"}
Xiao, Y., T.-H. Hsiao, U. Suresh, H.-I. H. Chen, X. Wu, S. E. Wolf and Y. Chen (2014). "A novel significance score for gene selection and ranking." Bioinformatics 30(6): 801–807.
:::

# SUPPLEMENTAL FILE APPENDIX

::: {custom-style="Legend"}
**S1 Figure.** Data quality, protein-level results, sensitivity and the proteins behind the pathways (11 pages). Contrast codes: F, PAS against VEH in females; M, the same in males; T×S, treatment × sex, the female PAS effect minus the male. (A) DIA-NN precursors and protein groups after the precursor and library q-value filters (≤ 0.01) and after each further filter; the last bar is the 1,962 proteins quantified, those detected in at least 5 mice, and their precursors. (B) Precursors and proteins identified in each run, one point per mouse. (C) Normalisation benchmark: within-group pooled coefficient of variation (PCV), median absolute deviation (PMAD) and estimate of variance (PEV) per method, for the full proteome and the MitoCarta proteins; lower is tighter. Only methods that keep limpa's protein standard errors were eligible, and the eligible method with the lowest PMAD was used (filled point). For the full proteome that is no normalisation (PMAD 0.409, against 0.442 for median centring), although its PCV and PEV are the higher of the two. (D) Share of each pellet's protein signal from MitoCarta proteins, one point per mouse. Sex p: Welch t-test of females against males; the PAS effect within each sex is the difference in percentage points with its 95% CI and Welch p. (E) Principal components of the 1,962 normalised proteins (centred, not scaled), one point per mouse with a 95% t-ellipse per group. The arrow is the pellet's MitoCarta share fitted onto the first two components (vegan envfit, 999 permutations). PERMANOVA (vegan adonis2, Euclidean distance, sequential terms sex, treatment and sex × treatment, 999 permutations) in the top right corner, bold at p ≤ 0.05. (F) PERMANOVA R² and p of each term on the unadjusted proteome, with the design terms alone and with the surrogate variable sv1 entered as the first sequential term (adonis2, Euclidean distance, 999 permutations, same seed). sv1 takes R² 0.22; sex explains 0.39 without it and 0.31 after it. (G) Per mouse, the share of signal from MitoCarta, contractile (GO:CC contractile muscle fibre) and haemoglobin proteins, the GO:CC compartment scores (mean of each protein's log2 abundance scaled across mice, over the set's proteins detected in at least 15 mice; n in brackets) and sv1, each scaled across the 20 mice for colour; shares printed in percent. (H) Every protein in each comparison contrast as a volcano plot, from limpa dpcDE with limma empirical Bayes on the main model (four group means plus sv1, sample weights); proteins at p ≤ 0.05 in light tones, at Benjamini-Hochberg FDR ≤ 0.05 outlined and named. Each strip gives the proteins at p ≤ 0.05 by direction, the count at FDR ≤ 0.05 and π0, the share of unchanged proteins estimated from the p-value distribution (limma propTrueNull); about 5% of the 1,962 proteins would pass the dashed line by chance. (I) The proteins each comparison contrast ranks highest by Π (Xiao et al. 2014: p raised to the absolute log2 fold change), up to 10 per contrast at Π ≤ 0.05, each protein listed once and drawn in all three contrasts. Π rewards large changes and controls no error rate, so these proteins are a ranking, not hits. Fill, log2 fold change; area, −log10 p; box, the contrast that chose the row; black ring, Benjamini-Hochberg FDR ≤ 0.05 (limpa dpcDE with limma empirical Bayes, main model, n = 5 mice per group). In brackets, the mice in which the protein was detected, VEH/PAS of 5 (F and M for T×S); a cross beside the cell that chose the row marks a compared group with the protein detected in fewer than 3 of its mice, where limpa's estimate leans on its detection model. (J) The PAS effect of each of the 1,962 proteins in females against males, coloured by the sex in which Π ≤ 0.05; dashed line, equal change in both sexes. Pearson r with its 95% CI and Spearman ρ over all proteins; proteins at Π ≤ 0.05 in both sexes named. (K) Proteins at p ≤ 0.05, FDR ≤ 0.10 and FDR ≤ 0.05 under each processing variant and model, each changing one choice from the baseline (model A), and how many of the baseline's 50 smallest p stay among the variant's 50. The variants: slope 0.5 and slope 1.0, limpa's detection probability curve refitted at that slope instead of 0.7; run depth instead of sv1 as the covariate; no adjustment, the group means alone; no sample weights; pellet share covariate, the pellet's MitoCarta share added to model A; without M PAS mouse 1, the re-injected male PAS run left out; models B and C as in O. The rows "run depth instead of sv1" and "no adjustment" check the choice of one surrogate variable. Shade, the log2 ratio of the count to the baseline's (one added to both): teal where the variant finds more, brown where it finds fewer. (L) Every protein at FDR ≤ 0.10 in the baseline, shaded by its FDR under each variant, its log2 fold change printed. (M) The covariates of each model of the protein fit, every model including the four group means: none; sv1 (the baseline); run depth in place of sv1; sv1 with the pellet's MitoCarta share; and models B and C as in O. One column per model, each term a box; grey lines join a term kept from one model to the next, red lines join sv1 and run depth where one replaces the other. Column heads give the design's columns, rank and residual degrees of freedom; every design is full rank. S1 Table (S_M_summary) gives each model's proteins at p ≤ 0.05, FDR ≤ 0.10 and FDR ≤ 0.05, median standard error and correlation with the baseline in each contrast. (N) Each protein's log2 fold change under each model against the baseline, one point per protein; line, equal change; ρ, Spearman correlation over all 1,962 proteins. (O) fgsea sets at FDR ≤ 0.05 under three models, counting every set (Figure 1 counts the distinct ones collapsePathways keeps). A, the main model: the four group means and sv1. B: the four group means with run depth (log2 precursors), the pellet's MitoCarta share and its contractile share of signal. C: model A with the two shares. Covariates z-scored; proteins fitted by limpa dpcDE with sample weights and limma empirical Bayes, each contrast as the first coefficient of an equivalent design; fgsea rerun on each model's moderated t with the same sets and settings. (P) The Figure 1A rows under each model: fill NES, area −log10 FDR, black ring at FDR ≤ 0.05. Right of the grid, fibre r: Pearson r between the set's leading-edge mean (each protein z-scored across mice) and the GO:CC contractile muscle fibre score at the contrast that chose the row, both with the four group means removed; a set made of contractile proteins follows that score by construction. (Q) GO Slim cellular compartments tested by fgsea on each contrast's moderated t in the full proteome (compartments of 15 proteins up to half the ranked genes; Benjamini-Hochberg FDR across the compartments). The compartments overlap heavily, so these FDRs tend to be too small. (R) The literature-informed and reactive oxygen species sets, one block per hypothesis, each label ending in the direction the hypothesis expected under PAS (↑ up, ↓ down, no arrow where it stated none); fgsea per contrast with FDR across the list. The literature-informed sets were named after the first contrast results had been seen; the ROS sets were named before. Fill NES, area −log10 FDR, black ring FDR ≤ 0.05; the coloured square after each name gives the set's database. (S) Every leading-edge protein (the genes that carry a set's fgsea enrichment score) of the 36 Figure 1A pathways in every mouse, one page per Figure 1A block, each block in two equal halves (a pathway cut by the break is named in both). A protein is drawn once per block (808 rows in all), under the first pathway, in Figure 1A order, whose leading edge lists it; the coloured bar and name at the left mark that pathway, numbered as in the block. Rows within a pathway are ordered by hierarchical clustering. Columns, the 20 mice by group, 1 to 5 within each. Cells, log2 abundance minus the protein's mean over its own sex's vehicle mice (scale ends at ±1.5; MitoCarta sets from the MitoCarta normalisation); grey, the protein was not detected in that mouse. The narrow columns at the right, numbered like the pathways, are filled where that pathway's leading edge also lists the protein. S1 Table lists every protein with its pathways.
:::

::: {custom-style="Legend"}
**S2 Figure.** Proteins of the complexes in Figure 2A. (A) Every measured protein of the 10 complexes, one panel per complex in Figure 2A's order, proteins ordered by their female log2 fold change. Bars, log2 fold change, PAS against VEH, in females and males with the 95% confidence interval; *, protein p ≤ 0.05; **, protein FDR ≤ 0.1. A sex's bar is left out where the protein was detected in fewer than 3 of that sex's ten pellets, where its value is the model's estimate for a protein not seen.
:::

::: {custom-style="Legend"}
**S1 Table.** Source data for Figure 1 and S1 Figure. Sheets A_rows to B_counts hold the Figure 1 panels, and sheets S_A_filtering to S_S_leading_edge hold the S1 Figure panels. Sheets protein_contrasts, contrast_fgsea, association_fgsea and protein_associations hold every protein and gene set result in the comparison contrasts and the trait associations. The index sheet describes every sheet and column.
:::

::: {custom-style="Legend"}
**S2 Table.** Source data for Figure 2 and S2 Figure. Sheets A_complexes to C_male_network hold the Figure 2 panels, and sheet S_A_complex_proteins holds the S2 Figure panel. Sheets link_density, network_edges and module_pathways hold the link-density tests, every physical link drawn and the over-representation test of every module. The index sheet describes every sheet and column.
:::
