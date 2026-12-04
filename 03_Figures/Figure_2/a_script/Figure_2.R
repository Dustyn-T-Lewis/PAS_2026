# Figure 2, pathways that track the phenotypes: panel A with its title and a one-line note under
# it, its legend (03_Figures/figure_legends.txt). Then Supplementary Figure 3, and Supplementary
# Table 2 with Supplementary Figure 3's rows and cells (Figure 2's flagged), every association fgsea
# and the protein-level associations behind them.
source(here::here("00_Setup", "Shared_functions", "figures.R"))
source(here::here("00_Setup", "Shared_functions", "tables.R"))

panels <- run_panels("Figure_2")
rows <- panels$A_trait_pathways$rows
enr <- readRDS(output_path("02_Statistics", "03_Enrichment", "enrichment.rds"))
fit <- readRDS(output_path("02_Statistics", "01_Fit", "fit.rds"))
figure <- panels$A_trait_pathways$plot +
  figure_annotation(
    "Pathways that track the phenotypes",
    sprintf(
      paste(
        "fgsea on trait association within sex, ≤ %d sets per sex per trait, none from Figure 1;",
        "ring: FDR ≤ %s; box: choosing trait; shade: its sex"
      ),
      panels$A_trait_pathways$rows_per_sex, ALPHA
    ),
    FIBRE_NOTE
  )
save_figure(figure, "Figure_2",
  height_mm = panels$A_trait_pathways$height_mm + notes_mm(FIBRE_NOTE)
)
figure_legend("Figure_2", values = list(
  alpha = ALPHA, rows_per_sex = panels$A_trait_pathways$rows_per_sex, fibre_df = enr$fibre_df
))

# Figure 2's sets are flagged in Supplementary Figure 3's sheets, which hold every one of them,
# with the trait that chose each in Figure 2, since Supplementary Figure 3 can list a set under an
# earlier trait.
supplements <- run_supplements("Figure_2")
s3 <- supplements$Supplementary_Figure_3$A_trait_pathways$data
stopifnot(all(rows$term %in% s3$rows$set))
figure_2_code <- set_names(rows$code, rows$term)
s3$rows <- mutate(s3$rows,
  in_figure_2 = set %in% rows$term, figure_2_chosen_in = unname(figure_2_code[set])
)
s3$cells <- mutate(s3$cells, in_figure_2 = set %in% rows$term)
supplements$Supplementary_Figure_3$A_trait_pathways$data <- s3

# Protein-level associations: those at FDR <= FDR_LOOSE, and every leading-edge protein of a Figure
# 2 row at the trait and sex that chose the row (the protein fgsea ranked for the gene).
leading_edge <- rows |>
  transmute(universe, sex, phenotype, gene = str_split(leading_edge, ";")) |>
  unnest(gene) |>
  distinct() |>
  mutate(in_leading_edge = TRUE)
associations <- fit$protein_associations |>
  mutate(ranked = one_per_gene(feature, gene, AveExpr), .by = c(universe, sex, phenotype)) |>
  left_join(leading_edge, by = c("universe", "sex", "phenotype", "gene")) |>
  mutate(in_figure_2_leading_edge = ranked & coalesce(in_leading_edge, FALSE)) |>
  filter(adj.P.Val <= FDR_LOOSE | in_figure_2_leading_edge) |>
  transmute(
    universe, phenotype, sex, feature, gene, estimate, ci_low, ci_high, t, df, P.Value,
    adj.P.Val, r, r_veh, r_pas, in_figure_2_leading_edge
  ) |>
  arrange(phenotype, sex, universe, P.Value)

write_figure_table(c(list(Figure_2 = panels), supplements),
  full = list(association_fgsea = enr$association_fgsea, protein_associations = associations),
  holds = c(
    association_fgsea = paste(
      "Every fgsea set at every trait within each sex, full proteome and MitoCarta (03_Enrichment)."
    ),
    protein_associations = sprintf(
      paste(
        "Protein associations with each trait within each sex (01_Fit; the protein regressed on",
        "the z-scored trait with the group means and sv1 fitted): those at FDR ≤ %.2f, and",
        "every leading-edge protein of a Figure 2 row at the trait and sex that chose it."
      ),
      FDR_LOOSE
    )
  )
)
