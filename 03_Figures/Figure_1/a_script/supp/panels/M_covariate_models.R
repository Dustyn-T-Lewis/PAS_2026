# Supplementary Figure 1M: the models that change the covariates of the protein fit
# (05_Sensitivity), drawn as YvO's design flow: one column per model, from fewest terms to most,
# each term a box; a grey line carries a term into the next model, a red line marks run depth and
# sv1 standing in for each other (r across the 20 mice, 03_Design). Each column is headed by the
# model, its columns, its rank (equal to the columns: every term is estimable) and its residual
# degrees of freedom. A second sheet gives each model's results in each comparison contrast:
# proteins at p <= 0.05, FDR <= 0.10 and FDR <= 0.05, the median standard error of the log2 fold
# change, and the Spearman correlation of its fold changes with the baseline's.
source(here::here("03_Figures", "Figure_1", "a_script", "supp", "covariate_models.R"))

TERMS <- c(
  groups = "Group means", sv1 = "sv1", depth = "Run depth", mito = "MitoCarta share",
  contractile = "Contractile share"
)
surrogate <- readRDS(output_path("01_Processing", "03_Design", "design.rds"))$surrogate
r_swap <- cor(surrogate$sv1, surrogate$run_depth_log2)

designs <- sens$model_designs |>
  mutate(x = match(variant, names(COVARIATE_NAMES))) |>
  arrange(x)
nodes <- designs |>
  mutate(term = str_split(terms, " \\+ ")) |>
  unnest(term) |>
  mutate(term = case_when(
    str_detect(term, "^(PAS|VEH)_") ~ "groups", term == "covariate" ~ "depth",
    .default = term
  )) |>
  distinct(variant, x, term) |>
  mutate(y = match(term, rev(names(TERMS))), swapped = term %in% c("sv1", "depth"))
# Into the next model: a term it keeps, or sv1 and run depth where one replaces the other.
next_nodes <- mutate(nodes, x = x - 1)
kept <- inner_join(nodes, next_nodes, by = c("x", "term"), suffix = c("", "_to"))
swaps <- inner_join(
  anti_join(filter(nodes, swapped), next_nodes, by = c("x", "term")),
  anti_join(filter(next_nodes, swapped), nodes, by = c("x", "term")),
  by = "x", suffix = c("", "_to")
)
edges <- bind_rows(kept, swaps) |>
  transmute(x, y, y_to, swap = !is.na(term_to))
header <- with(designs, sprintf(
  "%s\n%d cols, rank %d\n%d resid df",
  str_wrap(COVARIATE_NAMES[variant], 16), columns, rank, residual_df
))

plot <- ggplot() +
  geom_segment(
    aes(x, y, xend = x + 1, yend = y_to, colour = swap),
    edges,
    linewidth = 0.6
  ) +
  geom_label(
    aes(x, y, label = TERMS[term], colour = swapped & !term %in% "groups"), nodes,
    size = text_mm("dense"), label.size = 0.2, label.padding = unit(0.6, "mm"), fill = "white"
  ) +
  scale_colour_manual(values = c(`FALSE` = "grey45", `TRUE` = "#C0504D"), guide = "none") +
  scale_x_continuous(
    breaks = seq_along(COVARIATE_NAMES), labels = header, position = "top",
    expand = expansion(add = 0.45)
  ) +
  scale_y_continuous(expand = expansion(add = 0.5)) +
  labs(
    x = NULL, y = NULL, title = "Models Compared",
    subtitle = sprintf("red: sv1 and run depth stand in for each other (r = %.2f)", r_swap)
  ) +
  theme_figure() +
  theme(
    panel.grid = element_blank(), panel.border = element_blank(), axis.ticks = element_blank(),
    axis.text.y = element_blank(), axis.text.x.top = element_text(size = pt("dense"), face = "bold")
  )

baseline <- sens$covariate_proteins |>
  filter(variant == "baseline") |>
  select(feature, contrast, baseline = logFC)
results <- sens$covariate_proteins |>
  left_join(baseline, by = c("feature", "contrast")) |>
  summarise(
    median_se = median(se), rho = cor(logFC, baseline, method = "spearman"),
    .by = c(variant, contrast)
  ) |>
  left_join(
    select(mutate(sens$counts, variant = as.character(variant)), -tests, -top_shared),
    by = c("variant", "contrast")
  ) |>
  arrange(match(variant, names(COVARIATE_NAMES)), match(contrast, COMPARISON_CONTRASTS)) |>
  relocate(median_se, rho, .after = last_col())

list(
  plot = plot,
  data = list(
    designs = select(designs, variant, terms, columns, rank, residual_df), results = results
  )
)
