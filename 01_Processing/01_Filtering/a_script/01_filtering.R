# DIA-NN precursors to a filtered, contaminant-free matrix. The README gives the reason for each
# filter.

source(here::here("00_Setup", "Shared_functions", "helpers.R"))
library(limpa)

out <- stage_paths("01_Processing", "01_Filtering")

total_signal <- function(m) sum(2^m, na.rm = TRUE)

step_summary <- function(elist, step, signal_start) {
  tibble(
    step = step,
    precursors = nrow(elist),
    protein_groups = n_distinct(elist$genes$Protein.Group),
    pct_signal = 100 * total_signal(elist$E) / signal_start
  )
}

# Built from a vector so a dropped "|" at a line wrap cannot widen the pattern.
CONTAMINANT_FAMILIES <- str_c(
  "^(",
  str_c(
    c(
      "Krt[0-9][0-9a-z-]*", "Krtap[0-9][0-9a-z-]*",
      "Ig[hkl]c", "Igh[gmaed][0-9a-z-]*", "Ig[kl]v[0-9a-z-]*", "Jchain",
      "Hb[ab]-[a-z0-9]+", "Hba", "Hbb"
    ),
    collapse = "|"
  ),
  ")$"
)

# readDIANN reads the parquet report through nanoparquet, which limpa only suggests; naming it
# here keeps it in renv.lock.
stopifnot(requireNamespace("nanoparquet", quietly = TRUE))
# Protein.Ids is added for the cRAP check. log = TRUE is the default, so y$E is already log2.
# The q-value columns are limpa's set for a search with match-between-runs (vignette, "Data
# input"): every Q.Value and Lib.Q.Value in the report is already below Q_CUTOFF, so DIA-NN
# filtered on the library pass.
y <- readDIANN(
  input_path("report.parquet"),
  annotation.columns = c(
    "Protein.Group", "Protein.Ids", "Protein.Names", "Genes", "Proteotypic"
  ),
  q.columns = c("Q.Value", "Lib.Q.Value", "Lib.PG.Q.Value"),
  q.cutoffs = Q_CUTOFF
)

metadata <- readr::read_csv(input_path("metadata.csv"), show_col_types = FALSE) |>
  filter(include)
run_qc <- readxl::read_excel(input_path("report_stats.xlsx")) |>
  transmute(
    run = str_remove(str_extract(File.Name, "[^\\\\]+$"), "\\.raw$"),
    precursors = Precursors.Identified, proteins = Proteins.Identified
  ) |>
  inner_join(select(metadata, run, sample_id, group), by = "run")
open_report(out)

y <- y[, match(metadata$run, colnames(y))]
colnames(y) <- metadata$sample_id

# A data frame, not a tibble: limma subsets $targets with drop-style indexing.
y$targets <- as.data.frame(metadata)
rownames(y$targets) <- metadata$sample_id

# The subset limpa::removeNARows() performs, written out: in limpa 1.4.0 its EList method indexes
# with an extra empty subscript, which limma's `[.EList` rejects once any row is all missing.
y <- y[rowSums(!is.na(y$E)) > 0, ]

signal_start <- total_signal(y$E)

# Blood index: the alpha and beta globin share of each run's signal (Geyer et al. 2019, EMBO Mol
# Med: summed marker intensity over summed intensity of every quantified protein), log2, centred
# on the average run. Read before the peptide filters, which drop the globins' shared peptides;
# DIA-NN names one beta-globin group Hbbt1, so every Hba/Hbb group counts.
globin <- str_detect(y$genes$Genes, "^Hb[ab]")
linear <- replace(2^y$E, is.na(y$E), 0)
hb_index <- log2(colSums(linear[globin, ]) / colSums(linear))
hb_index <- hb_index - mean(hb_index)
summary_entering <- step_summary(y, "q-value filters passed", signal_start)

crap_only <- str_split(y$genes$Protein.Ids, ";") |>
  map_lgl(\(m) all(str_starts(m, "cRAP-")))

crap_detected <- tibble(
  protein = y$genes$Protein.Names[crap_only],
  signal = rowSums(2^y$E[crap_only, , drop = FALSE], na.rm = TRUE)
) |>
  summarise(
    precursors = n(), pct_signal = round(100 * sum(signal) / signal_start, 3),
    .by = protein
  ) |>
  arrange(desc(pct_signal))

y <- y[!crap_only, ]

summary_start <- step_summary(y, "cRAP groups removed", signal_start)

y <- filterNonProteotypicPeptides(y)
summary_proteotypic <- step_summary(y, "shared peptides removed", signal_start)

y <- filterCompoundProteins(y)
summary_compound <- step_summary(y, "compound groups removed", signal_start)

contaminant <- str_split(y$genes$Genes, ";") |>
  map_lgl(\(g) isTRUE(all(str_detect(g, CONTAMINANT_FAMILIES))))

removed <- tibble(
  symbol = y$genes$Genes[contaminant],
  signal = rowSums(2^y$E[contaminant, , drop = FALSE], na.rm = TRUE)
) |>
  summarise(precursors = n(), pct_signal = 100 * sum(signal) / signal_start, .by = symbol) |>
  arrange(desc(pct_signal))

y <- y[!contaminant, ]
summary_contaminants <- step_summary(y, "contaminants removed", signal_start)

filter_log <- bind_rows(
  summary_entering, summary_start, summary_proteotypic, summary_compound, summary_contaminants
)

saveRDS(
  list(y = y, run_qc = run_qc, filter_log = filter_log, hb_index = hb_index),
  file.path(out$data, "precursors_filtered.rds")
)

limma::plotDensities(y, legend = FALSE)
par(mar = c(4, 13, 1, 1))
barplot(rev(filter_log$precursors),
  names.arg = rev(filter_log$step), horiz = TRUE, las = 1, xlab = "precursors"
)
invisible(dev.off())

write_workbook(
  list(
    filter_log = filter_log,
    contaminants_removed = removed,
    crap_detected = crap_detected,
    run_qc = run_qc
  ),
  c(
    "Precursors, protein groups and share of signal entering filtering and after each filter.",
    "Contaminant symbols removed, with precursors and share of signal.",
    "cRAP entries the search appended, with precursors and share of signal.",
    "Per run: precursors and protein groups identified."
  ),
  out$workbook
)
