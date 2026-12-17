# Figure 1 B: the pathway sets that follow each trait within a sex: fgsea on the protein-trait
# association t (group means and sv1 fitted), FDR <= 0.05 and kept by fgsea::collapsePathways, per
# trait the three that rise with it and the three that fall, by FDR over both sexes, sets panel A
# lists passed over. Every row is drawn at every trait in both sexes, ringed at FDR <= 0.05 and
# boxed at the trait and sex that chose it. Bars under the
# grid count each trait's distinct significant sets, on panel A's scale. An association is
# co-movement across mice of one group and says nothing about what PAS did.
source(here::here("03_Figures", "Figure_1", "a_script", "pathway_rows.R"))

enrichment <- readRDS(output_path("02_Statistics", "03_Enrichment", "enrichment.rds"))

panel <- pathway_panel(
  enrichment, trait_rows(enrichment, skip = contrast_rows(enrichment)$term),
  "Pathways That Track the Traits",
  sprintf(
    "%d up, %d down per trait, none from A<br>box: the trait and sex that chose the row",
    TRAIT_ROWS, TRAIT_ROWS
  ),
  blocks = TRAIT_BLOCKS, chosen = c("sex", "phenotype")
)
c(panel, rows_each_way = TRAIT_ROWS)
