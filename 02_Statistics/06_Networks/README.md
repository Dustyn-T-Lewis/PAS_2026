# 06_Networks

Asks whether the proteins PAS changes sit in the same complexes. It describes how the 01_Fit results are arranged; it tests no PAS effect again.

| | |
|---|---|
| Reads | `02_Statistics/01_Fit/c_data/fit.rds`, `01_Processing/04_Gene_Sets/c_data/gene_sets.rds`, `00_Setup/Input/references/string_v12/` (protein info and physical links) |
| Writes | `c_data/06_networks.xlsx`, `c_data/networks.rds`, `b_reports/06_networks.pdf` |
| Run | `Rscript 02_Statistics/06_Networks/a_script/06_networks.R` |

## Method

- **Complexes.** The CORUM complexes whose mouse-level score (singscore, limma, 01_Fit) differs at p ≤ 0.05 in a comparison contrast. CORUM lists one assembly many times, so complexes are taken strongest first and one sharing half the smaller one's measured members with a complex already kept is folded into it (`fold_overlapping()`).
- **Networks.** Per sex, the proteins at p ≤ 0.05 joined by STRING v12 physical links at score ≥ 700, among the detected proteins STRING maps by gene symbol. Linked groups of three or more are kept.
- **Link density.** Links among the changed proteins against 2,000 draws of as many detected proteins matched on their number of links (`degree_matched_links()`, ten bins, seeded), for all, higher and lower proteins. Unmatched draws would mislead: the detected proteome is full of ribosomal and respiratory-chain hubs.
- **Modules.** `igraph::cluster_louvain` on each network (seeded). Each module of three or more is tested for over-representation of the GO:BP sets against the detected proteins (`fgsea::fora`, BH within sex) and named by its strongest set.

The draws and the over-representation shuffle proteins, not mice. Proteins of one complex rise and fall together, so their p-values are optimistic, and proteins that bind share annotations by construction.

## Results

- 21 complexes pass, 10 after folding. Three hold at FDR ≤ 0.05 in females, all lower with PAS: DDB2-COP9 signalosome, the 26S proteasome and MITRAC. The DDB2-COP9 complex also passes for treatment × sex, but its members were detected in at most one of ten male pellets, so that comparison is not interpretable. None holds at FDR in males.
- STRING maps 1,864 of 1,931 detected genes, with 6,537 physical links among them.
- Females: the 90 lower proteins share 26 links against 7.3 expected (p 0.0005); the 79 higher share 2 against 2.9 (p 0.80). Six modules: COP9 signalosome with Hsp90 co-chaperones, proteasome, importins, dynein, integrin adhesion, RNA-binding proteins.
- Males: the 113 lower proteins share 43 links against 13.8 (p 0.0005); the 71 higher share 11 against 1.4 (p 0.0005). Eight modules: spectrin-ankyrin skeleton, VCP-Ufd1-Npl4 with ribosomal proteins, lipid uptake, neurofilaments, dystrophin complex, troponin and thin filament, all lower; the calcium release unit, higher.
- Every module's top set passes FDR ≤ 0.05, which shows the modules are coherent and nothing more.
