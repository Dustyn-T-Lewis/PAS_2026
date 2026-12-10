# Sex-specific skeletal muscle proteome responses to pipecolic acid plus succinate in mice with hindlimb ischaemia

*Proteomics sections: Methods, Results, Discussion, Conclusion. Working title. Wet-lab protocols (animal model, sample preparation, acquisition) are outside this analysis and are written elsewhere. Every number comes from the step workbooks or Supplementary Tables 1 and 2; rerun the pipeline before changing one.*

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

P-values were adjusted by the Benjamini-Hochberg method within universe and contrast. Results are reported in two tiers. The first is a false discovery rate (FDR) of 0.05 or below. The second is nominal, p ≤ 0.05 without adjustment, reported with the count expected by chance and treated as exploratory. Nominal proteins are ranked by Π = p^|log2 fold change| (Xiao et al. 2014), which rewards large changes and controls no error rate. Each protein table records the mice per group in which the protein was detected, since limpa returns an estimate for a protein never observed in a group.

### *Gene set analysis*

Gene sets were GO biological process, Reactome, Hallmark and KEGG (MSigDB 2026.1, mouse orthologs) for the full proteome and MitoCarta pathways for the mitochondrial universe, each tested when 15 to 500 of its genes were detected (10 to 500 for MitoCarta). Proteins were ranked by moderated t, one protein per gene, and tested with fgsea (Korotkevich et al. 2021) at 10,000 permutations, adjusted within contrast and collection. Redundant sets were removed with fgsea's collapsePathways: among the sets at FDR ≤ 0.05 in a test, taken in order of p, a set is kept only if it stays enriched (p ≤ 0.05) after conditioning on each more significant set. The sets kept are called distinct below.

fgsea permutes genes, so its FDR is too small when the proteins of a set are correlated. Each set was therefore also scored per mouse with singscore (Foroutan et al. 2018) and the score tested across mice with limma, a test that permutes no genes.

### *Pellet composition and sensitivity analyses*

Mitochondrial enrichment differed between pellets, so each pellet was described by its MitoCarta share of signal, its contractile-protein share and a contractile muscle fibre score (GO cellular component). Every pathway reported carries the correlation between its leading-edge proteins and the contractile score across mice, group means removed (fibre r). The protein model was refitted under nine variants: detection slope 0.5 and 1.0, measured run depth in place of the surrogate variable, no covariate, no sample weights, the re-injected run removed, the MitoCarta share added, and two models that adjust for pellet composition (model B: run depth, MitoCarta share and contractile share; model C: the main model plus both shares). The gene set analysis was repeated under models B and C.

### *Associations with traits*

Each protein was regressed on each z-scored trait within one sex, with the group means and the surrogate variable fitted, so an association means co-movement among mice of one sex given the same treatment. Pathways were tested with fgsea on the association t. An association describes covariation across ten mice per sex and says nothing about what PAS did.

### *Protein complexes and networks*

Two analyses asked whether the proteins PAS changed belong to the same assemblies. First, CORUM 5.3 complexes (Steinkamp et al. 2025) with at least five measured members were scored per mouse with singscore and tested with limma, as for the gene sets. CORUM lists one assembly under several entries, so complexes at p ≤ 0.05 in any contrast were taken in order of p, and a complex sharing at least half the measured members of the smaller one with a complex already kept was folded into it. Second, within each sex the proteins at p ≤ 0.05 were joined by STRING v12 physical interactions (Szklarczyk et al. 2023) at a combined score ≥ 700, among the detected proteins STRING maps by gene symbol. The number of links among the changed proteins was compared with 2,000 random draws of as many detected proteins matched on their number of links (ten bins), separately for proteins higher and lower with PAS. Linked groups of three or more proteins were split into modules by Louvain clustering, and each module was tested for over-representation of GO biological process sets against the detected proteins (fgsea's fora, adjusted within sex) and named by its strongest set. The random draws and the over-representation test shuffle proteins, not mice. They describe how the changed proteins are arranged and add no evidence that PAS changed them.

### *Multivariate structure and exploratory analyses*

Principal component analysis and PERMANOVA (vegan, Euclidean distance, 999 permutations) described the full proteome. Co-abundance modules (WGCNA; Langfelder and Horvath 2008) were examined as an exploratory analysis and are not reported as findings. The version of every package is pinned in `renv.lock`; the seed was 20260910 for every stochastic step.

## RESULTS

### *Proteome overview*

Of 26,310 precursors in 2,309 protein groups passing the q-value filters, 21,600 in 2,094 groups remained after filtering, and 1,962 proteins met the detection threshold, 595 of them in MitoCarta (Supplementary Figure 1F to I). Sex explained 39% of proteome variance (PERMANOVA p = 0.001), treatment 4% (p = 0.29) and their interaction 4% (p = 0.24) (Supplementary Figure 1J, K). MitoCarta proteins carried 45 to 52% of signal in female pellets and 52 to 61% in male pellets (p = 1.9 × 10⁻⁸) with no difference by treatment (p = 0.83). Sex and pellet composition therefore coincide, and the comparisons below are PAS against VEH within a sex.

### *Protein-level response to PAS*

Three proteins passed FDR ≤ 0.05, all lower with PAS in females: the COP9 signalosome subunits Cops8 (log2 fold change −2.08, FDR 0.025) and Cops3 (−1.25, FDR 0.022), and the dual-specificity phosphatase Dusp3 (−1.39, FDR 0.022). All three stayed at FDR ≤ 0.10 under every sensitivity variant, and none changed sign (Supplementary Figure 2E, F). No protein passed FDR ≤ 0.05 in males (smallest FDR 0.094) or for the interaction (smallest 0.21).

At FDR ≤ 0.10 there were 18 proteins in females and 4 in males. The female proteins were 14 lower with PAS (Cops3, Cops8, Dusp3, Mapk12, Appl1, Ugp2, Hook3, Ppp2r5e, Cand2, Prkar1a, Ipo5, Cul5, Sugt1, Mgll) and 4 higher (Dbi, Arl6ip5, Plbd2, Dynll2). The four male proteins were all lower (Cd36, Cd34, Nufip2, Slc2a4), and none held under every variant.

The nominal tier was larger: 177 proteins in females (82 up, 95 down), 193 in males (74 up, 119 down) and 162 for the interaction, against 98 expected by chance in each (Supplementary Figure 1O). The share of true effects estimated from the p-value distributions was 7.9% in females, 2.8% in males and 9.7% for the interaction.

Ranked by Π, the female list was led by the proteins above together with Sik3 and Atox1. The male list was led by lower neurofilament and peripherin (Nefl, Prph), lower myosin-binding proteins (Mybpc1, Mybph), lower Cd34 and Slc2a4, and higher S100a9. The interaction list was led by contractile proteins (Mybph, Tpm1, Tmod4, Tnni2, Acta1, Tnnc2, Tnnt3), each with a more positive PAS effect in females than in males (Supplementary Figure 2A). Forty of the 142 interaction proteins at Π ≤ 0.05 were never detected in at least one of the four groups, 33 of them in PAS males, so those estimates rest on limpa's model.

The two sexes shared little. Eleven proteins reached p ≤ 0.05 in both, against 17 expected if the lists were independent; ten of the eleven changed in the same direction (Phkb, Phka1, Tom1l2, Cdc37 and Cul5 down; Lnpk, Atp2a1, Rtn4, Pdlim5 and Hhatl up). Across all 1,962 proteins the female and male fold changes were uncorrelated (r = 0.01) (Supplementary Figure 2B).

### *Pathways shifted by PAS*

In females, 190 of 1,502 sets passed FDR ≤ 0.05, 167 of them lower with PAS, and 374 reached nominal p ≤ 0.05. In males 98 passed (76 lower) and 252 were nominal; for the interaction 104 passed and 269 were nominal. Of these, 33, 30 and 27 were distinct (Figure 1A). Every fgsea call agreed in direction with its singscore test, but the singscore test, which permutes no genes, supported them unevenly: 140 of the 190 female sets reached p ≤ 0.05 and 106 reached FDR ≤ 0.05, against 37 and 0 of the 98 male sets and 76 and 1 of the 104 interaction sets.

In females the leading sets were lower with PAS: antigen processing by the proteasome (NES −2.44, FDR 2 × 10⁻⁵), cell cycle (−2.20), protein modification (−2.09) and phosphorylation (−2.08). Their leading edges share proteasome subunits, ubiquitin-conjugating enzymes, the COP9 signalosome and its cullin partners (Psma5, Psmc2, Ube2k, Ube2m, Ube2n, Cops3, Cops8, Cand1, Cand2, Cul5) (Figure 2). Myogenesis rose (NES 2.01) but tracked the contractile score (fibre r = 0.97) and lost significance under models B and C (FDR 0.87).

In males the leading sets were also lower with PAS: cytoskeleton organisation (NES −2.12, FDR 2 × 10⁻⁹), actin filament organisation (−2.23), plasma membrane organisation (−2.11) and cell adhesion (−1.79). Endoplasmic reticulum organisation rose (NES 2.46, FDR 5 × 10⁻⁶; Rtn4, Reep1, Emc1, Emc7, Jagn1). All five held under models B and C.

For the interaction, detoxification of reactive oxygen species was higher in females relative to males (NES 2.15, FDR 0.003; Prdx5, Prdx6, Sod1, Gpx1, Txnrd2), as was the MitoCarta set for ROS and glutathione metabolism (NES 2.00, FDR 0.007). Striated muscle contraction gave the strongest interaction (NES 2.48) but tracked the contractile score (fibre r = 0.94).

Modelling pellet composition removed many calls: counting MitoCarta sets, 19 of 35 distinct female sets, 4 of 30 male sets and 19 of 32 interaction sets lost FDR ≤ 0.05 under model B or C (Supplementary Figure 2C, D). Figure 1 draws 36 of these sets: the five with the smallest FDR in each direction for each contrast, a set passed over when two thirds of its leading-edge proteins are those of a stronger set in the same block, and six MitoCarta sets. The mouse-level test supported 16 of the 36 at p ≤ 0.05: six of ten female rows, three of ten male rows, five of ten interaction rows and two of six MitoCarta rows. Figure 2 draws the proteins of those 16.

Three further results sit in the nominal tier or in side lists. GO Slim compartments placed endoplasmic reticulum proteins higher with PAS in both sexes (NES 1.77 and 1.75, both FDR < 10⁻⁵) and cytoskeleton proteins lower in males (NES −1.93) (Supplementary Figure 2G). Among sets named from the literature, proteasome-mediated protein catabolism was lower in females (NES −2.35), and striated muscle contraction moved in opposite directions (females 2.08, males −2.03) (Supplementary Figure 2H). MitoCarta lysine metabolism, the pathway that handles pipecolate, was nominally higher in females (NES 1.55, p = 0.047, list FDR 0.13). The sets just outside FDR 0.05 repeated the themes inside it: regulation of protein catabolism and cellular oxidant detoxification in females, regulation of actomyosin structure and the response to TGF-β in males.

**INSERT FIGURE 1 HERE**

**Figure 1.** Pathways shifted by PAS. (A) fgsea on each comparison contrast's moderated t (Female, PAS against VEH in females; Male, in males; Treatment × sex, the female PAS effect minus the male). Each contrast block lists the five sets with the smallest FDR in each direction among that contrast's sets at FDR ≤ 0.05, those fgsea::collapsePathways keeps, so no stronger set explains them, a set listed once and passed over when two thirds of its leading-edge proteins are those of a stronger set in the block, sorted by NES. The last block lists six MitoCarta sets, tested among the MitoCarta proteins under their own normalisation and grouped by the contrast that chose them. Each set is drawn in all three contrasts. Fill, NES; area, −log10 FDR; black ring, FDR ≤ 0.05; box, the contrast that chose the row; coloured square, the set's database. (B) Pathways that track the traits: fgsea on the protein-trait association t within each sex (group means and sv1 fitted); per trait, the 3 sets with the smallest FDR that rise with it and the 3 that fall, over both sexes, among the sets at FDR ≤ 0.05 that fgsea::collapsePathways keeps, sets in A passed over; drawn and keyed as A, each row boxed at the trait and sex that chose it. An association is co-movement across mice of the same group and says nothing about what PAS did. Bars under both grids: distinct sets at FDR ≤ 0.05 per column, up above zero and down below, by database, all columns on one scale. Trait codes as in Supplementary Figure 1E.

### *Pellet composition*

No share of signal changed with PAS in either sex (p ≥ 0.19). Two composition scores moved nominally: the sarcoplasmic reticulum membrane score rose in females (+0.60, 95% CI 0.23 to 0.97, p = 0.007), and the contractile muscle fibre score fell in males (−0.38, 95% CI −0.75 to −0.002, p = 0.049) (Supplementary Figure 1N).

### *Proteins and pathways that track the traits*

Five protein-trait associations passed FDR ≤ 0.05 out of 12 trait-by-sex screens: Cpa3 and Actg1 with soleus octanoylcarnitine conductance in females (both negative), Fabp4 and Tubb2a with plantaris pyruvate conductance in males (both positive), and Ufl1 with soleus pyruvate conductance in males (negative). Nominal associations numbered 47 to 169 per screen, against 98 expected by chance; nine of the twelve screens exceeded that number.

Pathway associations were far more numerous: 23 to 289 sets at FDR ≤ 0.05 per screen, 770 in females and 674 in males in total (Figure 1B, Supplementary Figure 3). In both sexes, mice with larger fibres had higher oxidative phosphorylation and respiratory electron transport proteins (females NES 1.98, males 2.04), and in females higher ribosomal proteins (NES 2.15). In females, capillary density rose with proteins of SRP-dependent membrane targeting (NES 2.64) and fell with myofibril assembly (NES −2.76; fibre r = 0.93). The singscore test supported few of these calls: 1 of 118 for female capillary density, 1 of 74 for female CSA and 29 of 289 for male capillary density reached p ≤ 0.05, against 142 of 198 for female soleus octanoylcarnitine conductance.

### *Proteins behind the pathway calls*

Figure 2 shows the leading-edge proteins of the 16 rows confirmed at the mouse level, as the log2 fold change in each sex; Supplementary Figure 4 shows them mouse by mouse. The female rows are carried by proteins lower in four or five PAS females (Cops3, Cops8, Cand1, Cand2, Dusp3, Cul5, Cdc37). Several of these proteins were not detected in most male pellets, so their sex comparison is uninformative. The male cytoskeleton rows are carried by Mybpc1, Mybph, Tpm1, Tnnt3, Nefl, Nefm and Prph, several of which correlate with the contractile score as single proteins even where the set does not. The interaction rows for ROS detoxification show small, consistent increases in PAS females without a matching change in males.

**INSERT FIGURE 2 HERE**

**Figure 2.** Proteins behind the pathway calls. The 16 Figure 1A rows that hold at the mouse level: the set's singscore, one value per mouse, differs at the contrast that chose the row (limma, p ≤ 0.05), a test that permutes no genes. One row per pathway, grouped by the Figure 1A block that lists it, with its NES and FDR at that contrast. Each box is one leading-edge protein, up to 8 per pathway, those with the largest absolute log2 fold change at that contrast; the box is split, female left and male right, and filled by the log2 fold change, PAS against VEH, in that sex (clipped at ±1.5; MitoCarta sets from the MitoCarta normalisation). Thick edge, protein p ≤ 0.05 in that sex; dot, protein FDR ≤ 0.1. A protein can sit in several pathways. Supplementary Figure 4 draws the same proteins mouse by mouse, for every Figure 1 row, with the mice in which a protein was not detected.

### *Protein complexes and networks*

The pathway rows in Figure 2 repeat the same proteins, so we asked which assemblies those proteins belong to (Figure 3). Twenty-one CORUM complexes differed at the mouse level in at least one contrast (p ≤ 0.05), ten after folding repeated entries. Three passed FDR ≤ 0.05, all lower in PAS females: a CUL4-DDB2 complex that contains the COP9 signalosome (FDR = 0.0001), the 26S proteasome (FDR = 0.019) and MITRAC, the complex IV assembly intermediate (FDR = 0.028). The first two differ in kind. Three of the six measured members of the signalosome complex reached p ≤ 0.05 alone, each with a log2 fold change beyond −1 (Cops8, Cops3, Gps1), while nearly all 19 proteasome subunits fell slightly and only three reached p ≤ 0.05 alone (Figure 3B). The signalosome complex also passed FDR for the treatment-by-sex interaction (FDR = 0.011), but each of its six members was detected in at most one of the ten male pellets, so the male side of that comparison rests on model-based estimates and the interaction is not interpreted. No complex passed FDR in males; the dystrophin-sarcoglycan and ZFAND2B-VCP complexes were lower at p ≤ 0.05.

Physical interaction networks gave the same picture from a different starting point. STRING mapped 1,864 of the 1,931 detected genes. In females, the 90 proteins lower with PAS shared 26 physical links where 7 were expected from degree-matched draws (p = 0.0005), and the 79 higher proteins shared 2 where 3 were expected (p = 0.80; Supplementary Table 3). The linked proteins formed six modules: the COP9 signalosome with Hsp90 and its co-chaperones Cdc37 and Sugt1, the proteasome, importins, dynein, integrin adhesion and RNA-binding proteins (Figure 3C). In males, the 113 lower proteins shared 43 links where 14 were expected and the 71 higher proteins 11 where 1 was expected (both p = 0.0005). Seven male modules were lower (spectrin-ankyrin skeleton, neurofilaments, troponin, thin filament, dystrophin complex, lipid uptake around Cd36, and VCP-Ufd1-Npl4 with ribosomal proteins) and one was higher, the calcium release unit of the sarcoplasmic reticulum (Ryr1, Casq2, Trdn, Jph2, Hrc, Atp2a1; Figure 3D). No module was shared between the sexes. Each module's strongest GO biological process set passed FDR ≤ 0.05 and names it in Figure 3, which confirms that the modules are coherent assemblies and does not test PAS again.

**INSERT FIGURE 3 HERE**

**Figure 3.** Protein complexes and networks. (A) The 10 CORUM complexes whose mouse-level score differs in a comparison contrast (limma on singscore, p ≤ 0.05), a complex that shares half its measured members with a stronger one folded into it; (n), measured members. Bars, the difference in the complex's score, PAS minus VEH, in each sex, with its 95% confidence interval; *, p ≤ 0.05; **, FDR ≤ 0.05 over every scored set. (B) The measured proteins of the 3 complexes that pass FDR ≤ 0.05 in A: log2 fold change, PAS against VEH, in each sex with its 95% confidence interval; *, protein p ≤ 0.05; **, protein FDR ≤ 0.1. A sex's bar is left out where the protein was detected in fewer than 3 of that sex's ten pellets, where its value is the model's estimate for a protein not seen. (C, D) The proteins at p ≤ 0.05 for PAS against VEH in females (C) and males (D), joined by STRING v12 physical links (score ≥ 700) among the 1864 of 1931 detected proteins STRING maps; linked groups of three or more, each in its own cell. A module (Louvain cluster, 14 in all) is named by its most over-represented GO:BP set against the detected proteins (fgsea::fora, FDR ≤ 0.05 within sex). Fill, log2 fold change; area, −log10 Π (p raised to the absolute log2 fold change); ring and bold name, protein FDR ≤ 0.1; hulls, pink where the module's mean is lower with PAS and green where higher. Subtitles give the physical links among the proteins lower with PAS against the mean of 2,000 draws of as many detected proteins matched on their number of links (Supplementary Table 3). The draws and the naming shuffle proteins, not mice, so C and D show that the changed proteins cluster in complexes and do not test the PAS effect again.

### *Exploratory analyses*

WGCNA gave 15 modules of 34 to 285 proteins. No module eigengene reached p ≤ 0.05 in any contrast, and 10 of the 15 never re-formed in subsampled rebuilds, so the modules are not interpreted.

## DISCUSSION

PAS changed few proteins in the gastrocnemius pellet, changed no mitochondrial protein at FDR ≤ 0.10, and changed different proteins in each sex. Treatment explained 4% of proteome variance against 39% for sex, and female and male fold changes were uncorrelated. What did change was not scattered. In both sexes the proteins lower with PAS fell within physically interacting complexes about three times more often than matched random proteins, and the complexes differed between females and males, in part because the female complexes were rarely detected in male pellets. The data support one firm female result, one nominal male pattern and two smaller signals.

The firm result is lower protein-turnover machinery in PAS females. It holds at three levels that do not share their assumptions: single proteins (Cops3, Cops8 and Dusp3 at FDR ≤ 0.05, under all nine analytical variants), pathways (proteasome-dependent catabolism, confirmed at the mouse level and under both composition models) and complexes (the COP9 signalosome complex, the 26S proteasome and MITRAC at FDR ≤ 0.05). The COP9 signalosome removes NEDD8 from cullins and so regulates cullin-RING ubiquitin ligases (Lyapina et al. 2001). Its partners moved with it: Cand1, which binds cullins that carry no NEDD8 (Liu et al. 2002), the muscle paralogue Cand2, Cul5, ubiquitin-conjugating enzymes and proteasome subunits. Cullin-RING ligases and their regulators control striated muscle development and atrophy (Blondelle et al. 2020), and the atrophy-induced F-box protein atrogin-1 acts within one (Gomes et al. 2001).

Whether less of this machinery helps or harms the muscle cannot be read from abundance. The loss-of-function literature argues against assuming benefit: cardiomyocyte deletion of Csn8 impairs cullin deneddylation and proteasomal degradation and causes necrosis and heart failure in mice (Su et al. 2011), and knockdown of CSN3 blocks differentiation of C2C12 myoblasts (Ba et al. 2017). Those are near-complete losses, and the present change is a partial decrease in a mitochondria-enriched pellet, so neither predicts its consequence. We found no report linking pipecolic acid or succinate to the COP9 signalosome in muscle. Whether males respond the same way is unknown: the signalosome subunits were detected in at most one male pellet, so the result is a female finding and not evidence of a sex difference. One testable route exists: Cand2 protein is under mTORC1 translational control in cardiomyocytes (Górska et al. 2021), and pipecolic acid stimulates mTOR signalling in C2C12 myotubes (Sato et al. 2016). Immunoblots of signalosome subunits, Cand2 and neddylated cullins in whole-muscle lysate would establish whether the change exists outside the pellet and whether cullin neddylation follows it.

Dusp3 and the kinases beside it form a weaker female theme. Dusp3 (VHR) dephosphorylates ERK1 and ERK2 (Todd et al. 1999); Mapk12, Prkar1a, Ppp2r5e, Sik3 and Appl1 were lower at FDR ≤ 0.10 or by Π. This nominates the MAPK axis for phospho-specific measurement and supports no claim about pathway activity.

In males nothing passed FDR ≤ 0.05, at the protein or the complex level, and the pattern is nominal. It is nonetheless organised: the lower proteins form the spectrin-ankyrin skeleton, neurofilaments, troponin, the thin filament and the dystrophin complex, with lower Cd36 and Slc2a4, and the higher proteins form the calcium release unit of the sarcoplasmic reticulum. Two readings are open, and these data cannot choose between them. The first is preparative. Mitochondrial fractions from skeletal muscle carry sarcoplasmic reticulum and transverse-tubule proteins because the organelles are tethered (Liu et al. 2015), and the contractile fibre score fell in PAS male pellets (p = 0.049), so PAS male pellets may have carried less myofibrillar and more reticular material. The second is biological. Succinate released from exercising muscle acts through SUCNR1 on non-myofibre cells to remodel innervation and extracellular matrix (Reddy et al. 2020), and the receptor is reported in muscle-resident macrophages and not in fibres (Abdelmoez et al. 2023), so a succinate effect on nerve-associated and structural proteins is plausible. Whole-lysate measurement and fibre typing would separate the two.

The reticulum signal is the one theme the sexes share. Endoplasmic reticulum proteins rose with PAS in both (FDR < 10⁻⁵ in each), the sarcoplasmic reticulum membrane score rose in females, and Atp2a1 was higher in both. The interaction contrast added one signal that did not follow pellet composition: mitochondrial antioxidant proteins (peroxiredoxins, Sod1, Gpx1, Txnrd2) were modestly higher in females relative to males under both composition models.

Two expectations were not met. Burke et al. (2026) proposed that PAS raises energy status and translational capacity; here cytoplasmic translation was nominally lower in PAS females and no energy-status set changed. And no mitochondrial protein changed at FDR ≤ 0.10 in a fraction prepared to find such changes. The model here is ischaemia where theirs was immobilisation, so this is an absence of support and not a contradiction. The sexes may also differ in state when treated: female C57BL/6 mice recover blood flow more slowly than males after femoral artery ligation (Peng et al. 2011), so PAS may meet muscles at different ischaemic burdens.

The trait associations are hypothesis-generating. Five proteins passed FDR, each in one trait and one sex, and the mouse-level test supported almost none of the pathway associations. The respiratory conductances were measured in soleus and plantaris while the proteome is gastrocnemius.

Several limitations shape these conclusions. Five mice per group gives 15 residual degrees of freedom, so the absence of male or interaction proteins at FDR ≤ 0.05 is weak evidence of no effect. The sample is a mitochondria-enriched pellet whose composition differs by sex, which is why every claim here is a within-sex contrast. Proteins undetected in a group carry model-based estimates. fgsea's gene-permutation FDR overstates certainty for correlated proteins, and the network tests share that weakness: they shuffle proteins, so they show arrangement and not effect. The nominal tier contains, by construction, about 98 false positives per contrast against 162 to 193 observed, and the networks are built from that tier.

## CONCLUSION

In mice with hindlimb ischaemia, PAS left mitochondrial proteins unchanged and altered a small, organised set of others that differed by sex. Females showed lower COP9 signalosome, cullin-RING and proteasome machinery, at the protein, pathway and complex levels and after multiple-testing correction. Males showed a nominal reduction in membrane-skeleton, neurofilament and thin-filament complexes with a higher calcium release unit, a pattern that pellet composition could produce. The female result is the one to validate first, in whole-muscle lysate, with cullin neddylation as the functional readout.

## REFERENCES

Abdelmoez AM, Dmytriyeva O, Zurke YX, et al. Cell selectivity in succinate receptor SUCNR1/GPR91 signaling in skeletal muscle. Am J Physiol Endocrinol Metab. 2023;324(4):E289-E298. doi:10.1152/ajpendo.00009.2023

Ba MA, Surina J, Singer CA, et al. Knockdown of subunit 3 of the COP9 signalosome inhibits C2C12 myoblast differentiation via NF-KappaB signaling pathway. BMC Pharmacol Toxicol. 2017;18(1):47. doi:10.1186/s40360-017-0154-5

Blondelle J, Biju A, Lange S. The role of cullin-RING ligases in striated muscle development, function, and disease. Int J Mol Sci. 2020;21(21):7936. doi:10.3390/ijms21217936

Burke BI, Valentino TR, Ismaeel A, et al. Exercise-associated microbial metabolites prevent skeletal muscle atrophy in adult female mice. Nat Commun. 2026;17(1):8512. doi:10.1038/s41467-026-74852-w

Demichev V, Messner CB, Vernardis SI, Lilley KS, Ralser M. DIA-NN: neural networks and interference correction enable deep proteome coverage in high throughput. Nat Methods. 2020;17(1):41-44. doi:10.1038/s41592-019-0638-x

Foroutan M, Bhuva DD, Lyu R, Horan K, Cursons J, Davis MJ. Single sample scoring of molecular phenotypes. BMC Bioinformatics. 2018;19(1):404. doi:10.1186/s12859-018-2435-4

Gomes MD, Lecker SH, Jagoe RT, Navon A, Goldberg AL. Atrogin-1, a muscle-specific F-box protein highly expressed during muscle atrophy. Proc Natl Acad Sci USA. 2001;98(25):14440-14445. doi:10.1073/pnas.251541198

Górska AA, Sandmann C, Riechert E, et al. Muscle-specific Cand2 is translationally upregulated by mTORC1 and promotes adverse cardiac remodeling. EMBO Rep. 2021;22(12):e52170. doi:10.15252/embr.202052170

Korotkevich G, Sukhov V, Budin N, Shpak B, Artyomov MN, Sergushichev A. Fast gene set enrichment analysis. bioRxiv. 2021. doi:10.1101/060012

Langfelder P, Horvath S. WGCNA: an R package for weighted correlation network analysis. BMC Bioinformatics. 2008;9:559. doi:10.1186/1471-2105-9-559

Leek JT, Storey JD. Capturing heterogeneity in gene expression studies by surrogate variable analysis. PLoS Genet. 2007;3(9):e161. doi:10.1371/journal.pgen.0030161

Li M, Cobbold SA, Smyth GK. Quantification and differential analysis of mass spectrometry proteomics data with probabilistic recovery of information from missing values. bioRxiv. 2025. doi:10.1101/2025.04.28.651125

Liu J, Furukawa M, Matsumoto T, Xiong Y. NEDD8 modification of CUL1 dissociates p120CAND1, an inhibitor of CUL1-SKP1 binding and SCF ligases. Mol Cell. 2002;10(6):1511-1518. doi:10.1016/S1097-2765(02)00783-9

Liu Z, Du X, Deng J, et al. The interactions between mitochondria and sarcoplasmic reticulum and the proteome characterization of mitochondrion-associated membrane from rabbit skeletal muscle. Proteomics. 2015;15(15):2701-2704. doi:10.1002/pmic.201400493

Lyapina S, Cope G, Shevchenko A, et al. Promotion of NEDD8-CUL1 conjugate cleavage by COP9 signalosome. Science. 2001;292(5520):1382-1385. doi:10.1126/science.1059780

Peng X, Wang J, Lassance-Soares RM, et al. Gender differences affect blood flow recovery in a mouse model of hindlimb ischemia. Am J Physiol Heart Circ Physiol. 2011;300(6):H2027-H2034. doi:10.1152/ajpheart.00004.2011

Rath S, Sharma R, Gupta R, et al. MitoCarta3.0: an updated mitochondrial proteome now with sub-organelle localization and pathway annotations. Nucleic Acids Res. 2021;49(D1):D1541-D1547. doi:10.1093/nar/gkaa1011

Reddy A, Bozi LHM, Yaghi OK, et al. pH-gated succinate secretion regulates muscle remodeling in response to exercise. Cell. 2020;183(1):62-75.e17. doi:10.1016/j.cell.2020.08.039

Ritchie ME, Phipson B, Wu D, et al. limma powers differential expression analyses for RNA-sequencing and microarray studies. Nucleic Acids Res. 2015;43(7):e47. doi:10.1093/nar/gkv007

Sato T, Ito Y, Nagasawa T. Regulatory effects of the L-lysine metabolites, L-2-aminoadipic acid and L-pipecolic acid, on protein turnover in C2C12 myotubes. Biosci Biotechnol Biochem. 2016;80(11):2168-2175. doi:10.1080/09168451.2016.1210499

Steinkamp R, Tsitsiridis G, Brauner B, et al. CORUM in 2024: protein complexes as drug targets. Nucleic Acids Res. 2025;53(D1):D651-D657. doi:10.1093/nar/gkae1033

Su H, Li J, Menon S, et al. Perturbation of cullin deneddylation via conditional Csn8 ablation impairs the ubiquitin-proteasome system and causes cardiomyocyte necrosis and dilated cardiomyopathy in mice. Circ Res. 2011;108(1):40-50. doi:10.1161/CIRCRESAHA.110.230607

Szklarczyk D, Kirsch R, Koutrouli M, et al. The STRING database in 2023: protein-protein association networks and functional enrichment analyses for any sequenced genome of interest. Nucleic Acids Res. 2023;51(D1):D638-D646. doi:10.1093/nar/gkac1000

Todd JL, Tanner KG, Denu JM. Extracellular regulated kinases (ERK) 1 and ERK2 are authentic substrates for the dual-specificity protein-tyrosine phosphatase VHR. J Biol Chem. 1999;274(19):13271-13280. doi:10.1074/jbc.274.19.13271

Xiao Y, Hsiao TH, Suresh U, et al. A novel significance score for gene selection and ranking. Bioinformatics. 2014;30(6):801-807. doi:10.1093/bioinformatics/btr671

## Notes

- References were checked against Crossref or PubMed on 2026-12-08 (title, authors, journal, volume, issue, pages, DOI); the eleven added on 2026-12-09 were checked against their PubMed records, from abstracts and not full texts.
- The figure legends in Results are copies of `figure_legends.txt` as filled on that date; paste them again if a rerun changes a number.
