# Scores every tested pathway set and CORUM complex in each mouse with singscore on the full
# matrix, and every MitoCarta pathway on the mitochondrial matrix. A score is the mean
# within-mouse rank of the members and uses no group label; 01_Fit tests it.
# Inputs: 02_Quantification's proteins.rds; 04_Gene_Sets' gene_sets.rds.
# Outputs: c_data/scores.rds and the report.

source(here::here("00_Setup", "Shared_functions", "helpers.R"))
library(singscore)

out <- stage_paths("01_Processing", "05_Scores")
quant <- readRDS(output_path("01_Processing", "02_Quantification", "proteins.rds"))
gene_sets <- readRDS(output_path("01_Processing", "04_Gene_Sets", "gene_sets.rds"))
targets <- quant$proteins$targets

# One protein per gene by average abundance, named by its first symbol, as fgsea ranks them.
symbol <- set_names(first_symbol(quant$proteins$genes$Genes), rownames(quant$proteins))
by_gene <- function(E) {
  keep <- one_per_gene(rownames(E), symbol[rownames(E)], rowMeans(E))
  m <- E[keep, ]
  rownames(m) <- symbol[rownames(m)]
  m
}
collections <- list(
  full = c(gene_sets$tested$full, gene_sets$complexes),
  mito = gene_sets$tested$mito
)
genes <- map(quant$E_norm, by_gene)
sets <- map(collections, \(c) unlist(unname(c), recursive = FALSE))
scores <- map2(genes, sets, \(m, s) multiScore(rankGenes(m), upSetColc = s)$Scores)
# Each set's measured members: its genes among the ones ranked.
members <- map2(genes, sets, \(m, s) map_int(s, \(g) sum(g %in% rownames(m))))
set_collection <- collection_of(c(collections$full, collections$mito))

open_report(out)
iwalk(scores, \(s, universe) {
  walk(unique(set_collection[rownames(s)]), \(collection) {
    rows <- rownames(s)[set_collection[rownames(s)] == collection]
    heatmap(s[rows, , drop = FALSE],
      scale = "row", labRow = NA, cexCol = 0.6, main = collection,
      col = hcl.colors(50, "Blue-Red 3"), ColSideColors = unname(GROUP_COLOURS[targets$group])
    )
  })
})
invisible(dev.off())

print(table(set_collection[unlist(map(scores, rownames))]))
saveRDS(
  list(scores = scores, collection = set_collection, members = members),
  file.path(out$data, "scores.rds")
)
