# Precursors to a quantified, MitoCarta-annotated protein matrix. limpa's workflow normalises
# nothing beyond DIA-NN's Precursor.Normalised, so the full proteome is used as quantified; the
# MitoCarta universe is median-centred on its own proteins, so its results do not depend on how
# much non-mitochondrial protein each pellet carried. The README gives the reasons. The dpcQuant
# fit is cached in c_data/ (dpcquant_cached()).

source(here::here("00_Setup", "Shared_functions", "helpers.R"))
library(limpa)

DPC_SLOPE <- 0.7

out <- stage_paths("01_Processing", "02_Quantification")
y <- readRDS(output_path("01_Processing", "01_Filtering", "precursors_filtered.rds"))$y
quantified <- dpcquant_cached(y, DPC_SLOPE, out$data)
open_report(out)

dpc_cn <- dpcCN(y$E)
dpc_on <- dpcON(y$E, robust = TRUE)

dpc_parameters <- tibble(
  estimator = c("dpcCN", "dpcON(robust)"),
  intercept = c(dpc_cn$dpc[1], dpc_on$dpc[1]),
  slope = c(dpc_cn$dpc[2], dpc_on$dpc[2])
)
# plotDPC jitters its points.
set.seed(SEED)
plotDPC(dpc_cn)
plotAveVsMis(y)

# The detection bar sits at the smallest group size, derived from the targets so dropping a
# mouse cannot leave the code and the stated rule disagreeing.
proteins <- quantified[
  filterByDetection(quantified, n.samples = min(table(quantified$targets$group))),
]

# MitoCarta matched on symbol or UniProt accession: symbol alone misses renamed genes.
mitocarta <- readxl::read_excel(input_path("references", "mouse_mitocarta_3.0.xls"), sheet = 2) |>
  transmute(symbol = Symbol, accession = UniProt)
group_symbols <- str_split(proteins$genes$Genes, ";")
group_accessions <- str_split(rownames(proteins), ";")
proteins$genes$is_mito <- map_lgl(group_symbols, \(g) any(g %in% mitocarta$symbol)) |
  map_lgl(group_accessions, \(a) any(a %in% mitocarta$accession))

pct_mito <- 100 * colSums(2^proteins$E[proteins$genes$is_mito, ]) / colSums(2^proteins$E)
mito_sex_p <- t.test(pct_mito ~ proteins$targets$sex)$p.value
group <- factor(proteins$targets$group, FIGURE_GROUPS)
boxplot(pct_mito ~ group, outline = FALSE, ylab = "% signal from MitoCarta proteins")
stripchart(pct_mito ~ group, vertical = TRUE, add = TRUE, pch = 16)

universes <- list(full = rep(TRUE, nrow(proteins)), mito = proteins$genes$is_mito)
E_norm <- list(full = proteins$E, mito = normalise_columns(proteins$E[universes$mito, ], "median"))

limma::plotDensities(E_norm$full, group = group, col = GROUP_COLOURS[levels(group)])
plotMDSUsingSEs(proteins, pch = 16, col = GROUP_COLOURS[as.character(group)])
legend("bottomleft", levels(group), col = GROUP_COLOURS[levels(group)], pch = 16, bty = "n")
invisible(dev.off())

saveRDS(
  list(
    proteins = proteins, E_norm = E_norm, universes = universes, pct_mito = pct_mito,
    mito_sex_p = mito_sex_p
  ),
  file.path(out$data, "proteins.rds")
)
write_workbook(
  list(
    dpc_parameters = dpc_parameters,
    mito_share = tibble(
      sample_id = colnames(proteins), group = proteins$targets$group, pct_mito_signal = pct_mito
    )
  ),
  c(
    "Detection-probability curve intercept and slope, by estimator.",
    "Per mouse: MitoCarta share of signal."
  ),
  out$workbook
)
