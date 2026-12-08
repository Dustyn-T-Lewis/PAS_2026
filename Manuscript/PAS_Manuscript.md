# Sex-specific skeletal muscle proteome responses to pipecolic acid plus succinate in mice with hindlimb ischaemia

*Proteomics sections: Methods, Results, Discussion, Conclusion. Working title. Wet-lab protocols (animal model, sample preparation, acquisition) are outside this analysis and are written elsewhere. Every number comes from the step workbooks or Supplementary Tables 1 to 3; rerun the pipeline before changing one.*

## METHODS

### *Animals, treatment and tissue*

Proteomics was run on gastrocnemius from 20 mice with a ligated femoral artery, five per sex and treatment, given pipecolic acid plus succinate (PAS) or vehicle (VEH). PAS was previously reported to attenuate immobilisation atrophy in adult female mice (Burke et al. 2026). One mitochondria-enriched pellet was prepared from each muscle. Fibre cross-sectional area (CSA), capillary density, satellite cells per fibre and three respiratory conductances (soleus with pyruvate, plantaris with pyruvate, soleus with octanoylcarnitine) were measured in the same mice and enter this analysis only as traits against which the proteome is tested.

### *Mass spectrometry and database search*

Samples were acquired by data-independent acquisition and searched together in DIA-NN (Demichev et al. 2020). One run that identified 703 protein groups, against a median of 1,430, was re-injected, and the re-injection replaced it, giving one run per mouse.

### *Precursor filtering and protein quantification*

Precursors were read with limpa (Li et al. 2025) at q ≤ 0.01 for the precursor, library precursor and library protein-group q-values. Precursors missing in every run, contaminant-only groups, peptides shared between protein groups, compound protein groups, and keratin, immunoglobulin and haemoglobin groups were removed in that order. Protein abundances were estimated from the remaining precursors with limpa's detection-probability curve (dpcQuant, slope 0.7), which models missing values instead of imputing them and returns a standard error for each protein in each mouse. Proteins detected in fewer than five mice were dropped.

Two universes were analysed: the full proteome, and the proteins in MitoCarta 3.0 (Rath et al. 2021), matched on gene symbol or UniProt accession. For each universe, no normalisation, median centring, quantile and cyclic loess normalisation were scored on within-group spread before any contrast was examined. Only the first two keep limpa's standard errors valid, and the one with the lower pooled median absolute deviation was used: no normalisation for the full proteome and median centring for MitoCarta.

### *Statistical model*

All analyses were run in R 4.6.0. One linear model was fitted to all 20 mice with limpa (dpcDE, sample weights) and limma (Ritchie et al. 2015): four group means and one surrogate variable (sva; Leek and Storey 2007), which tracked run depth (r = 0.85 with log2 precursors identified) and did not differ by treatment. Three contrasts answer the study's questions: PAS against VEH in females, PAS against VEH in males, and the treatment-by-sex interaction (the female PAS effect minus the male). Because limpa's precision weights differ by protein, each contrast was refitted as a coefficient of an equivalent design (contrastAsCoef) before empirical Bayes moderation, so its standard error is exact.

P-values were adjusted by the Benjamini-Hochberg method within universe and contrast. Results are reported in two tiers. The first is a false discovery rate (FDR) of 0.05 or below. The second is nominal, p ≤ 0.05 without adjustment, reported with the count expected by chance and treated as exploratory. Three statistics accompany each nominal protein: Π = p^|log2 fold change| (Xiao et al. 2014), a ranking that controls no error rate; the TREAT p-value for a change beyond 1.2-fold (McCarthy and Smyth 2009); and the local false sign rate from adaptive shrinkage (Stephens 2017). Each protein table records the mice per group in which the protein was detected, since limpa returns an estimate for a protein never observed in a group.

### *Gene set analysis*

Gene sets were GO biological process, Reactome, Hallmark and KEGG (MSigDB 2026.1, mouse orthologs) for the full proteome and MitoCarta pathways for the mitochondrial universe, each tested when 15 to 500 of its genes were detected (10 to 500 for MitoCarta). Proteins were ranked by moderated t, one protein per gene, and tested with fgsea (Korotkevich et al. 2021) at 10,000 permutations, adjusted within contrast and collection. Significant sets were grouped by the overlap of their leading edges (average-linkage Jaccard tree cut at 0.70), and each group is shown by its smallest set within 10-fold of the group's best p.

fgsea permutes genes, so its FDR is too small when the proteins of a set are correlated. Each set was therefore also scored per mouse with singscore (Foroutan et al. 2018) and the score tested across mice with limma, a test that permutes no genes.

### *Pellet composition and sensitivity analyses*

Mitochondrial enrichment differed between pellets, so each pellet was described by its MitoCarta share of signal, its contractile-protein share and a contractile muscle fibre score (GO cellular component). Every pathway reported carries the correlation between its leading-edge proteins and the contractile score across mice, group means removed (fibre r). The protein model was refitted under nine variants: detection slope 0.5 and 1.0, measured run depth in place of the surrogate variable, no covariate, no sample weights, the re-injected run removed, the MitoCarta share added, and two models that adjust for pellet composition (model B: run depth, MitoCarta share and contractile share; model C: the main model plus both shares). The gene set analysis was repeated under models B and C.

### *Associations with traits*

Each protein was regressed on each z-scored trait within one sex, with the group means and the surrogate variable fitted, so an association means co-movement among mice of one sex given the same treatment. Pathways were tested with fgsea on the association t. An association describes covariation across ten mice per sex and says nothing about what PAS did.

### *Multivariate structure and exploratory analyses*

Principal component analysis and PERMANOVA (vegan, Euclidean distance, 999 permutations) described the full proteome. CORUM complex scores and co-abundance modules (WGCNA; Langfelder and Horvath 2008) were examined as exploratory analyses and are not reported as findings. Package versions are listed in `00_Setup/package_versions.csv`; the seed was 20260910 for every stochastic step.

## RESULTS

### *Proteome overview*

Of 26,310 precursors in 2,309 protein groups passing the q-value filters, 21,600 in 2,094 groups remained after filtering, and 1,962 proteins met the detection threshold, 595 of them in MitoCarta (Supplementary Figure 1F to I). Sex explained 39% of proteome variance (PERMANOVA p = 0.001), treatment 4% (p = 0.29) and their interaction 4% (p = 0.24) (Supplementary Figure 1J, K). MitoCarta proteins carried 45 to 52% of signal in female pellets and 52 to 61% in male pellets (p = 1.9 × 10⁻⁸) with no difference by treatment (p = 0.83). Sex and pellet composition therefore coincide, and the comparisons below are PAS against VEH within a sex.

### *Protein-level response to PAS*

Three proteins passed FDR ≤ 0.05, all lower with PAS in females: the COP9 signalosome subunits Cops8 (log2 fold change −2.08, FDR 0.025) and Cops3 (−1.25, FDR 0.022), and the dual-specificity phosphatase Dusp3 (−1.39, FDR 0.022). All three stayed at FDR ≤ 0.10 under every sensitivity variant, and none changed sign (Supplementary Figure 2E, F). No protein passed FDR ≤ 0.05 in males (smallest FDR 0.094) or for the interaction (smallest 0.21).

At FDR ≤ 0.10 there were 18 proteins in females and 4 in males. The female proteins were 14 lower with PAS (Cops3, Cops8, Dusp3, Mapk12, Appl1, Ugp2, Hook3, Ppp2r5e, Cand2, Prkar1a, Ipo5, Cul5, Sugt1, Mgll) and 4 higher (Dbi, Arl6ip5, Plbd2, Dynll2). The four male proteins were all lower (Cd36, Cd34, Nufip2, Slc2a4), and none held under every variant.

The nominal tier was larger: 177 proteins in females (82 up, 95 down), 193 in males (74 up, 119 down) and 162 for the interaction, against 98 expected by chance in each (Supplementary Figure 1O). The share of true effects estimated from the p-value distributions was 7.9% in females, 2.8% in males and 9.7% for the interaction. Of the nominal proteins, 88, 90 and 96 also reached TREAT p ≤ 0.05 for a change beyond 1.2-fold, and 5, 1 and 0 reached a local false sign rate of 0.05.

Ranked by Π, the female list was led by the proteins above together with Sik3 and Atox1. The male list was led by lower neurofilament and peripherin (Nefl, Prph), lower myosin-binding proteins (Mybpc1, Mybph), lower Cd34 and Slc2a4, and higher S100a9. The interaction list was led by contractile proteins (Mybph, Tpm1, Tmod4, Tnni2, Acta1, Tnnc2, Tnnt3), each with a more positive PAS effect in females than in males (Supplementary Figure 2A). Forty of the 142 interaction proteins at Π ≤ 0.05 were never detected in at least one of the four groups, 33 of them in PAS males, so those estimates rest on limpa's model.

The two sexes shared little. Eleven proteins reached p ≤ 0.05 in both, against 17 expected if the lists were independent; ten of the eleven changed in the same direction (Phkb, Phka1, Tom1l2, Cdc37 and Cul5 down; Lnpk, Atp2a1, Rtn4, Pdlim5 and Hhatl up). Across all 1,962 proteins the female and male fold changes were uncorrelated (r = 0.01) (Supplementary Figure 2B).

### *Pathways shifted by PAS*

In females, 190 of 1,502 sets passed FDR ≤ 0.05, 167 of them lower with PAS, and 374 reached nominal p ≤ 0.05. In males 98 passed (76 lower) and 252 were nominal; for the interaction 104 passed and 269 were nominal. Grouped by leading edge, these reduce to 29, 33 and 26 distinct sets (Figure 1). Every fgsea call agreed in direction with its singscore test, but the singscore test, which permutes no genes, supported them unevenly: 140 of the 190 female sets reached p ≤ 0.05 and 106 reached FDR ≤ 0.05, against 37 and 0 of the 98 male sets and 76 and 1 of the 104 interaction sets.

In females the leading sets were lower with PAS: antigen processing by the proteasome (NES −2.44, FDR 2 × 10⁻⁵), cell cycle (−2.20), protein modification (−2.09) and phosphorylation (−2.08). Their leading edges share proteasome subunits, ubiquitin-conjugating enzymes, the COP9 signalosome and its cullin partners (Psma5, Psmc2, Ube2k, Ube2m, Ube2n, Cops3, Cops8, Cand1, Cand2, Cul5) (Figure 3). Myogenesis rose (NES 2.01) but tracked the contractile score (fibre r = 0.97) and lost significance under models B and C (FDR 0.87).

In males the leading sets were also lower with PAS: cytoskeleton organisation (NES −2.12, FDR 2 × 10⁻⁹), actin filament organisation (−2.23), plasma membrane organisation (−2.11) and cell adhesion (−1.79). Endoplasmic reticulum organisation rose (NES 2.46, FDR 5 × 10⁻⁶; Rtn4, Reep1, Emc1, Emc7, Jagn1). All five held under models B and C.

For the interaction, detoxification of reactive oxygen species was higher in females relative to males (NES 2.15, FDR 0.003; Prdx5, Prdx6, Sod1, Gpx1, Txnrd2), as was the MitoCarta set for ROS and glutathione metabolism (NES 2.00, FDR 0.007). Striated muscle contraction gave the strongest interaction (NES 2.48) but tracked the contractile score (fibre r = 0.94).

Modelling pellet composition removed many calls: 20 of 31 distinct female sets, 6 of 33 male sets and 18 of 31 interaction sets lost FDR ≤ 0.05 under model B or C (Supplementary Figure 2C, D). Figure 1 draws 36 of these sets: the five with the smallest FDR in each direction for each contrast, and six MitoCarta sets. Nineteen of the 36 had an absolute fibre r below 0.5 and held under both models; Figure 3 draws their proteins.

Three further results sit in the nominal tier or in side lists. GO Slim compartments placed endoplasmic reticulum proteins higher with PAS in both sexes (NES 1.77 and 1.75, both FDR < 10⁻⁵) and cytoskeleton proteins lower in males (NES −1.93) (Supplementary Figure 2G). Among sets named from the literature, proteasome-mediated protein catabolism was lower in females (NES −2.35), and striated muscle contraction moved in opposite directions (females 2.08, males −2.03) (Supplementary Figure 2H). MitoCarta lysine metabolism, the pathway that handles pipecolate, was nominally higher in females (NES 1.55, p = 0.047, list FDR 0.13). The sets just outside FDR 0.05 repeated the themes inside it: regulation of protein catabolism and cellular oxidant detoxification in females, regulation of actomyosin structure and the response to TGF-β in males.

**INSERT FIGURE 1 HERE**

**Figure 1.** Pathways shifted by PAS. (A) fgsea on each comparison contrast's moderated t (Female, PAS against VEH in females; Male, in males; Treatment × sex, the female PAS effect minus the male). Each contrast block lists the five sets with the smallest FDR in each direction among that contrast's sets at FDR ≤ 0.05, one per group of sets sharing a leading edge, a set listed once, sorted by NES. The last block lists six MitoCarta sets, tested among the MitoCarta proteins under their own normalisation and grouped by the contrast that chose them. Each set is drawn in all three contrasts, with three columns to its right. Fill, NES; area, −log10 FDR; black ring, FDR ≤ 0.05; box, the contrast that chose the row; coloured square, the set's database. Fibre r: Pearson r between the set's leading-edge mean (each protein z-scored across the 20 mice) and the GO:CC contractile muscle fibre score, both with the four group means removed (df 15), at the contrast that chose the row; the shade runs from white at r = 0 to dark grey at an absolute r of 1. FDR B/C: the larger of the set's fgsea FDRs at that contrast under model B (group means, run depth, MitoCarta share and contractile share) and model C (model A plus the two shares), area and ring as in the grid (Supplementary Figure 2D). Leading edge: the share of the set in the leading edge at the contrast that chose the row, labelled leading-edge proteins over set size. (B) Pathways that track the traits: fgsea on the protein-trait association t within each sex (group means and sv1 fitted), up to 3 sets per sex per trait at FDR ≤ 0.05, one per group of sets sharing a leading edge, sets in A passed over; drawn and keyed as A, each row boxed at the trait that chose it, with its fibre r and leading-edge share there. Models B and C were not fitted for trait associations. An association is co-movement across mice of the same group and says nothing about what PAS did. Bars under both grids: distinct sets at FDR ≤ 0.05 per column, up above zero and down below, by database, all columns on one scale. Trait codes as in Supplementary Figure 1E.

### *Pellet composition*

No share of signal changed with PAS in either sex (p ≥ 0.19). Two composition scores moved nominally: the sarcoplasmic reticulum membrane score rose in females (+0.60, 95% CI 0.23 to 0.97, p = 0.007), and the contractile muscle fibre score fell in males (−0.38, 95% CI −0.75 to −0.002, p = 0.049) (Supplementary Figure 1N).

### *Proteins and pathways that track the traits*

Five protein-trait associations passed FDR ≤ 0.05 out of 12 trait-by-sex screens: Cpa3 and Actg1 with soleus octanoylcarnitine conductance in females (both negative), Fabp4 and Tubb2a with plantaris pyruvate conductance in males (both positive), and Ufl1 with soleus pyruvate conductance in males (negative). Nominal associations numbered 47 to 169 per screen, against 98 expected by chance; nine of the twelve screens exceeded that number.

Pathway associations were far more numerous: 23 to 289 sets at FDR ≤ 0.05 per screen, 770 in females and 674 in males in total (Figure 2, Supplementary Figure 3). In both sexes, mice with larger fibres had higher oxidative phosphorylation and respiratory electron transport proteins (females NES 1.98, males 2.04), and in females higher ribosomal proteins (NES 2.15). In females, capillary density rose with proteins of SRP-dependent membrane targeting (NES 2.64) and fell with myofibril assembly (NES −2.76; fibre r = 0.93). The singscore test supported few of these calls: 1 of 118 for female capillary density, 1 of 74 for female CSA and 29 of 289 for male capillary density reached p ≤ 0.05, against 142 of 198 for female soleus octanoylcarnitine conductance.

**INSERT FIGURE 2 HERE**

**Figure 2.** Pathways that track the phenotypes. fgsea on the protein-trait association t within each sex, up to 2 sets per sex per trait at FDR ≤ 0.05, one per group of sets sharing a leading edge, sets in Figure 1 passed over; drawn and keyed as Figure 1, each row shaded in its trait's colour and boxed at the trait that chose it; bars right of the grid, the leading-edge share at that trait. Fibre r as in Figure 1 (df 15), at the trait that chose the row. Models B and C were not fitted for trait associations. An association is co-movement across mice of the same group and says nothing about what PAS did. Supplementary Figure 3 draws the same grid at greater depth; Supplementary Table 2 gives the protein-level associations behind each row.

### *Proteins behind the pathway calls*

Figure 3 shows the leading-edge proteins of the 19 composition-robust rows in each mouse. The female rows are carried by proteins lower in four or five PAS females (Cops3, Cops8, Cand1, Cand2, Dusp3, Cul5, Cdc37). Several of these proteins were not detected in most male pellets, so their sex comparison is uninformative. The male cytoskeleton rows are carried by Mybpc1, Mybph, Tpm1, Tnnt3, Nefl, Nefm and Prph, several of which correlate with the contractile score as single proteins even where the set does not. The interaction rows for ROS detoxification show small, consistent increases in PAS females without a matching change in males.

**INSERT FIGURE 3 HERE**

**Figure 3.** Proteins behind the main pathway calls. The 19 Figure 1 rows whose absolute fibre r is below 0.5 and whose FDR stays at or below 0.05 under both models B and C, each at the contrast that chose it: up to 8 of the set's leading-edge proteins, those with the largest absolute log2 fold change there. Cells, log2 abundance minus the protein's mean over its own sex's vehicle mice, clipped at ±1.5; MitoCarta sets from the MitoCarta normalisation. A white dot marks a mouse in which the protein was not detected (limpa's estimate). Mice 1 to 5 within each group; top bars, group, contractile muscle fibre score (GO:CC, z within sex) and the MitoCarta share of signal. Left strips: the Figure 1 block, then the protein's own absolute fibre r (white at 0, dark grey at 1), which shows when a row passes on its whole leading edge but its largest changes are contractile proteins. Slice titles, the contrast that chose the row, NES and FDR. Supplementary Figure 4 draws the other Figure 1 rows and every Figure 2 row.

### *Exploratory analyses*

WGCNA gave 15 modules of 34 to 285 proteins. No module eigengene reached p ≤ 0.05 in any contrast, and 10 of the 15 never re-formed in subsampled rebuilds, so the modules are not interpreted.

## DISCUSSION

PAS left the bulk gastrocnemius proteome largely unchanged, and the changes it did produce differed by sex. Treatment explained 4% of proteome variance against 39% for sex. Three proteins passed multiple-testing correction, all in females, and the female and male fold changes were uncorrelated across the proteome. PAS was first reported to attenuate immobilisation atrophy in adult female mice (Burke et al. 2026). In this ischaemia model the proteome also responds most clearly in females.

The firmest finding is lower Cops3, Cops8 and Dusp3 in PAS females. It passed FDR ≤ 0.05, held under all nine analytical variants, and Dusp3 was detected in every mouse. Cops3 and Cops8 are subunits of the COP9 signalosome, which removes NEDD8 from cullins and so regulates cullin-RING ubiquitin ligases (Lyapina et al. 2001). The proteins around them in the FDR ≤ 0.10 list and in the leading edges point the same way: Cand1, which binds cullins that carry no NEDD8 (Liu et al. 2002), its paralogue Cand2, Cul5 itself, proteasome subunits and ubiquitin-conjugating enzymes were all lower. At the pathway level, proteasome-dependent catabolism was the strongest female signal, survived adjustment for pellet composition and was confirmed by the mouse-level singscore test. We read this as lower abundance of the cullin-RING and proteasome machinery in the pellets of PAS females. The atrophy-induced F-box protein atrogin-1 works within a cullin-RING (SCF) ligase (Gomes et al. 2001), so the direction fits protection from atrophy, but abundance of a regulator in a mitochondria-enriched pellet is not flux through the pathway. Immunoblots of these proteins and of neddylated cullins in whole-muscle lysate would test it.

Dusp3 and the kinases beside it form a second, weaker female theme. Dusp3 (VHR) dephosphorylates ERK1 and ERK2 (Todd et al. 1999); Mapk12 (p38γ), Prkar1a, Ppp2r5e, Sik3 and Appl1 were lower at FDR ≤ 0.10 or by Π. This is a list of signalling proteins moving together at nominal thresholds, several detected in fewer PAS than VEH females. It nominates the MAPK axis for phospho-specific measurement and supports no claim about pathway activity.

In males nothing passed FDR ≤ 0.05 at the protein level, and the result should be read as nominal. The pattern is nonetheless coherent: lower myosin-binding, thin-filament and neurofilament proteins, lower Cd36, Cd34 and Slc2a4, and higher endoplasmic reticulum proteins. Two cautions apply. The contractile muscle fibre score fell in PAS males (p = 0.049), so part of the cytoskeleton signal may reflect how much myofibrillar material each pellet carried and not a change in the muscle. And the singscore test confirmed none of the 98 male pathway calls at FDR ≤ 0.05, which marks them as gene-permutation results on correlated proteins. The sets that held under composition models B and C (cytoskeleton, actin filament and plasma membrane organisation, cell adhesion, endoplasmic reticulum organisation) are the ones worth following, with whole-lysate measurement and fibre typing as the tests.

The endoplasmic reticulum signal deserves separate mention because it is the one theme shared by the sexes. ER compartment proteins rose with PAS in both (FDR < 10⁻⁵ in each), the sarcoplasmic reticulum membrane score rose in females, and four of the ten proteins nominally changed in the same direction in both sexes are ER or SR membrane proteins (Atp2a1, Rtn4, Lnpk, Hhatl). The evidence is nominal at the protein level and consistent across independent views of the data. A shared effect on ER and SR membrane content is the hypothesis; SERCA and reticulon immunoblots in both sexes would test it.

The interaction contrast, which asks directly whether the response differs by sex, returned no protein at FDR ≤ 0.10. Its contractile-protein signal was large but tracked pellet composition (fibre r = 0.94) and rested partly on proteins not detected in PAS males. Its antioxidant signal did not: detoxification of reactive oxygen species and MitoCarta ROS and glutathione metabolism were higher in females relative to males, were independent of the contractile score and held under both composition models. The individual changes in peroxiredoxins, Sod1, Gpx1 and Txnrd2 are small. A modest, female-specific rise in mitochondrial antioxidant proteins is a reasonable reading.

Burke et al. (2026) proposed that PAS acts by raising cellular energy status and translational capacity. Neither appears here. Cytoplasmic translation was nominally lower in PAS females (NES −1.43, p = 0.023) and unchanged in males, and no energy-status set reached p ≤ 0.05 in either sex. A pellet enriched for mitochondria is a poor place to look for ribosomes, and the model here is ischaemia where theirs was immobilisation, so this is an absence of support and not a contradiction.

The trait associations are hypothesis-generating. Five proteins passed FDR, each in a single trait and sex, from ten mice. The pathway associations number in the hundreds, yet the mouse-level test supported almost none of them outside female soleus octanoylcarnitine conductance. The recurring pattern, larger fibres with more oxidative phosphorylation and ribosomal protein, matches expectation for muscle but could also arise from pellet composition, and these data cannot separate the two. The respiratory conductances were measured in soleus and plantaris while the proteome is gastrocnemius, which weakens those associations further.

Several limitations shape these conclusions. Five mice per group gives 15 residual degrees of freedom, so the absence of male or interaction proteins at FDR ≤ 0.05 is weak evidence of no effect. The sample is a mitochondria-enriched pellet whose composition differs by sex, which confounds any female-against-male comparison and is why every claim here is a within-sex contrast. Proteins undetected in a group carry model-based estimates. fgsea's gene-permutation FDR overstates certainty for correlated proteins; we reported the mouse-level test beside it. And the nominal tier contains, by construction, about 98 false positives per contrast against 162 to 193 observed.

## CONCLUSION

In mice with hindlimb ischaemia, PAS changed few gastrocnemius proteins and changed them differently in each sex. Females showed lower COP9 signalosome subunits and Dusp3, with lower cullin-RING and proteasome machinery behind them, a result that survived multiple-testing correction and every sensitivity analysis. Males showed a nominal reduction in cytoskeletal and contractile proteins that partly follows pellet composition. Endoplasmic reticulum proteins rose in both sexes, and mitochondrial antioxidant proteins rose more in females. The female ubiquitin-proteasome result is the finding to validate first, in whole-muscle lysate.

## REFERENCES

Burke BI, Valentino TR, Ismaeel A, et al. Exercise-associated microbial metabolites prevent skeletal muscle atrophy in adult female mice. Nat Commun. 2026;17(1):8512. doi:10.1038/s41467-026-74852-w

Demichev V, Messner CB, Vernardis SI, Lilley KS, Ralser M. DIA-NN: neural networks and interference correction enable deep proteome coverage in high throughput. Nat Methods. 2020;17(1):41-44. doi:10.1038/s41592-019-0638-x

Foroutan M, Bhuva DD, Lyu R, Horan K, Cursons J, Davis MJ. Single sample scoring of molecular phenotypes. BMC Bioinformatics. 2018;19(1):404. doi:10.1186/s12859-018-2435-4

Gomes MD, Lecker SH, Jagoe RT, Navon A, Goldberg AL. Atrogin-1, a muscle-specific F-box protein highly expressed during muscle atrophy. Proc Natl Acad Sci USA. 2001;98(25):14440-14445. doi:10.1073/pnas.251541198

Korotkevich G, Sukhov V, Budin N, Shpak B, Artyomov MN, Sergushichev A. Fast gene set enrichment analysis. bioRxiv. 2021. doi:10.1101/060012

Langfelder P, Horvath S. WGCNA: an R package for weighted correlation network analysis. BMC Bioinformatics. 2008;9:559. doi:10.1186/1471-2105-9-559

Leek JT, Storey JD. Capturing heterogeneity in gene expression studies by surrogate variable analysis. PLoS Genet. 2007;3(9):e161. doi:10.1371/journal.pgen.0030161

Li M, Cobbold SA, Smyth GK. Quantification and differential analysis of mass spectrometry proteomics data with probabilistic recovery of information from missing values. bioRxiv. 2025. doi:10.1101/2025.04.28.651125

Liu J, Furukawa M, Matsumoto T, Xiong Y. NEDD8 modification of CUL1 dissociates p120CAND1, an inhibitor of CUL1-SKP1 binding and SCF ligases. Mol Cell. 2002;10(6):1511-1518. doi:10.1016/S1097-2765(02)00783-9

Lyapina S, Cope G, Shevchenko A, et al. Promotion of NEDD8-CUL1 conjugate cleavage by COP9 signalosome. Science. 2001;292(5520):1382-1385. doi:10.1126/science.1059780

McCarthy DJ, Smyth GK. Testing significance relative to a fold-change threshold is a TREAT. Bioinformatics. 2009;25(6):765-771. doi:10.1093/bioinformatics/btp053

Rath S, Sharma R, Gupta R, et al. MitoCarta3.0: an updated mitochondrial proteome now with sub-organelle localization and pathway annotations. Nucleic Acids Res. 2021;49(D1):D1541-D1547. doi:10.1093/nar/gkaa1011

Ritchie ME, Phipson B, Wu D, et al. limma powers differential expression analyses for RNA-sequencing and microarray studies. Nucleic Acids Res. 2015;43(7):e47. doi:10.1093/nar/gkv007

Stephens M. False discovery rates: a new deal. Biostatistics. 2017;18(2):275-294. doi:10.1093/biostatistics/kxw041

Todd JL, Tanner KG, Denu JM. Extracellular regulated kinases (ERK) 1 and ERK2 are authentic substrates for the dual-specificity protein-tyrosine phosphatase VHR. J Biol Chem. 1999;274(19):13271-13280. doi:10.1074/jbc.274.19.13271

Xiao Y, Hsiao TH, Suresh U, et al. A novel significance score for gene selection and ranking. Bioinformatics. 2014;30(6):801-807. doi:10.1093/bioinformatics/btr671

## Notes

- References were checked against Crossref or PubMed on 2026-12-08 (title, authors, journal, volume, issue, pages, DOI).
- The three figure legends in Results are copies of `figure_legends.txt` as filled on that date; paste them again if a rerun changes a number.
