# Modules F: each module's three most over-represented sets (06_Modules: fgsea::fora
# against every detected gene), with the overlap, p and FDR, as a table.
source(here::here("00_Setup", "Shared_functions", "figures.R"))

modules <- readRDS(output_path("01_Processing", "06_Modules", "modules.rds"))
N_SETS <- 3

rows <- modules$content |>
  slice_min(p, n = N_SETS, by = module, with_ties = FALSE) |>
  arrange(factor(module, modules$modules), p) |>
  mutate(
    # Two sets from different databases can share a label, so those name their database.
    set = short_name(term),
    set = if_else(set %in% set[duplicated(set)], sprintf("%s (%s)", set, collection), set),
    y = -row_number(),
    stats = sprintf("%d / %d", overlap, size)
  )
module_rows <- summarise(rows,
  y = mean(y), stripe = match(first(module), modules$modules) %% 2 == 0,
  .by = module
)
header <- tibble(
  x = c(0, 0.16, 0.74, 0.84, 0.94), label = c("Module", "Set", "In module / set", "p", "FDR"),
  hjust = c(0, 0, 1, 1, 1)
)

plot <- ggplot(rows) +
  geom_tile(aes(0.5, y), filter(rows, module %in% module_rows$module[module_rows$stripe]),
    width = 1, height = 1, fill = "grey95"
  ) +
  geom_point(aes(0.005, y, fill = module), module_rows, shape = 22, size = 1.8, stroke = 0.2) +
  geom_text(aes(0.025, y, label = module), module_rows, hjust = 0, size = text_mm("dense")) +
  geom_point(aes(0.145, y, colour = collection), shape = 15, size = 1.3) +
  geom_text(aes(0.16, y, label = set), hjust = 0, size = text_mm("dense")) +
  geom_text(aes(0.74, y, label = stats), hjust = 1, size = text_mm("dense")) +
  geom_text(aes(0.84, y, label = sprintf("%.1g", p)), hjust = 1, size = text_mm("dense")) +
  geom_text(
    aes(0.94, y, label = sprintf("%.2g", fdr), fontface = if_else(fdr <= ALPHA, "bold", "plain")),
    hjust = 1, size = text_mm("dense")
  ) +
  geom_text(aes(x, 0.4, label = label, hjust = hjust), header,
    size = text_mm("dense"), fontface = "bold"
  ) +
  scale_fill_identity() +
  scale_colour_manual(values = DATABASE_COLOURS, name = "Database") +
  scale_x_continuous(limits = c(-0.02, 1.02), expand = expansion(0)) +
  scale_y_continuous(expand = expansion(add = 0.7)) +
  labs(
    title = "What Each Module Holds",
    subtitle = sprintf(
      "Top %d sets per module by over-representation p; FDR bold ≤ %s", N_SETS, ALPHA
    )
  ) +
  theme_figure() +
  theme(
    axis.text = element_blank(), axis.title = element_blank(), panel.grid.major = element_blank(),
    panel.border = element_blank(),
    axis.ticks = element_blank()
  )

list(plot = plot, data = select(rows, -y, -set, -stats))
