# Figure 3B: what each network module of panels C and D is. Each module's strongest
# over-represented GO:BP or Reactome set among the detected proteins (06_Networks: fgsea::fora, BH
# within sex), named by its hand name; (k of n), the module's proteins in the set. Proteins that
# bind one another share annotations, so these bars identify the modules and are no evidence of a
# PAS effect.
source(here::here("00_Setup", "Shared_functions", "figures.R"))

networks <- readRDS(output_path("02_Statistics", "06_Networks", "networks.rds"))
top <- networks$module_pathways |>
  filter(top) |>
  left_join(module_names(networks$nodes), by = "module") |>
  mutate(
    sex = factor(str_to_title(sex), names(SEX_COLOURS)),
    row = sprintf(
      "**%s** %s<br><span style='color:#555555'>%s (%d of %d)</span>",
      module, name, short_name(set), in_module, module_size
    )
  ) |>
  arrange(sex, padj) |>
  mutate(row = factor(row, rev(row)))
plot <- ggplot(top, aes(-log10(padj), row, fill = sex)) +
  geom_col(width = 0.6, alpha = 0.8) +
  geom_vline(xintercept = -log10(ALPHA), linetype = "dashed", linewidth = 0.25) +
  facet_grid(sex ~ ., scales = "free_y", space = "free_y") +
  scale_fill_manual(values = SEX_COLOURS, guide = "none") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.05))) +
  labs(
    x = "−log10 FDR", y = NULL, title = "Network Modules",
    subtitle = "top over-represented set<br>(k of n): module proteins in it"
  ) +
  theme_figure() +
  theme(
    panel.grid.major.y = element_blank(), strip.text.y = element_blank(),
    axis.text.y = ggtext::element_markdown(size = pt("dense"), lineheight = 1.1)
  )

list(
  plot = plot,
  modules = nrow(top),
  data = select(top, sex, module, name, module_genes, set, in_module, module_size, size, p, padj)
)
