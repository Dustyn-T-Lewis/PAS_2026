# Supplementary Figure 1 F: precursors and protein groups entering filtering (past the three q-value
# filters) and left after each filter (01_Filtering), then the proteins 02_Quantification keeps,
# those detected in at least as many mice as the smallest group holds, with their precursors.
source(here::here("00_Setup", "Shared_functions", "figures.R"))

# 01_Filtering's step names, as the panel prints them.
STEP_LABELS <- c(
  "q-value filters passed" = "passed q-value filters",
  "cRAP groups removed" = "cRAP-only groups removed",
  "shared peptides removed" = "shared peptides removed",
  "compound groups removed" = "compound groups removed",
  "contaminants removed" = "keratin, Ig, haemoglobin removed"
)

inputs <- c(
  filtering = output_path("01_Processing", "01_Filtering", "precursors_filtered.rds"),
  quantification = output_path("01_Processing", "02_Quantification", "proteins.rds")
)
filtered <- readRDS(inputs[["filtering"]])
proteins <- readRDS(inputs[["quantification"]])$proteins
detected_label <- sprintf("detected in ≥ %d mice", min(table(proteins$targets$group)))
steps <- filtered$filter_log |>
  mutate(step = STEP_LABELS[step]) |>
  add_row(
    step = detected_label,
    precursors = sum(filtered$y$genes$Protein.Group %in% rownames(proteins)),
    protein_groups = nrow(proteins)
  ) |>
  mutate(step = factor(step, rev(step))) |>
  select(-pct_signal) |>
  pivot_longer(c(precursors, protein_groups), names_to = "unit", values_to = "n") |>
  mutate(unit = factor(
    if_else(unit == "precursors", "Precursors", "Protein groups"),
    c("Precursors", "Protein groups")
  ))

plot <- ggplot(steps, aes(n, step)) +
  geom_col(aes(fill = step == detected_label), width = 0.65) +
  geom_text(aes(label = format(n, big.mark = ",")),
    hjust = -0.1, size = TEXT_MM, colour = "grey15"
  ) +
  facet_wrap(~unit, scales = "free_x") +
  scale_fill_manual(values = c(`TRUE` = "grey40", `FALSE` = "grey70"), guide = "none") +
  scale_x_continuous(
    labels = scales::label_comma(), breaks = scales::breaks_pretty(2),
    expand = expansion(mult = c(0, 0.3))
  ) +
  labs(
    x = "Count", y = NULL, title = "Filtering",
    subtitle = "Counts entering, after each filter, then the proteins quantified"
  ) +
  theme_figure() +
  theme(panel.grid.major.y = element_blank(), panel.spacing.x = unit(4, "mm"))

list(plot = plot, data = mutate(steps, step = as.character(step), unit = as.character(unit)))
