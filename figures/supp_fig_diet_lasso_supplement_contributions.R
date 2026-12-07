suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(readr)
})

repo <- "."
analysis_dir <- file.path(
  repo,
  "analysis/02_metabolites_vs_diet/metabolites_diet_lasso/output"
)

oof <- readRDS(file.path(analysis_dir, "metabolite_diet_oof_rsq.rds")) %>%
  group_by(metabolite) %>%
  slice_max(oof_rsq, n = 1, with_ties = FALSE) %>%
  ungroup()

feature_ve <- readRDS(
  file.path(analysis_dir, "metabolite_diet_stabSelFeat_featureVE.rds")
) %>%
  mutate(
    predictor_source = if_else(
      grepl("^supp_", feature, ignore.case = TRUE),
      "Supplement-derived nutrient",
      "Other dietary feature"
    )
  )

# The partial R-squared values quantify relative contributions within the final
# multivariable model. As in Figure 2, scale those contributions to each
# metabolite's out-of-fold R-squared so the stacked bar height remains the
# cross-validated variance explained.
plot_data <- feature_ve %>%
  group_by(metabolite) %>%
  mutate(
    feature_r2_proportion = feat_r2 / sum(feat_r2),
    n_selected_features = n_distinct(feature)
  ) %>%
  group_by(metabolite, predictor_source) %>%
  summarise(
    partial_r2_sum = sum(feat_r2),
    partial_r2_proportion = sum(feature_r2_proportion),
    n_features_in_source = n_distinct(feature),
    n_selected_features = first(n_selected_features),
    .groups = "drop"
  ) %>%
  left_join(oof %>% select(metabolite, oof_rsq), by = "metabolite") %>%
  mutate(scaled_variance_explained = partial_r2_proportion * oof_rsq)

metabolite_order <- oof %>%
  filter(metabolite %in% plot_data$metabolite) %>%
  arrange(desc(oof_rsq)) %>%
  pull(metabolite)

plot_data <- plot_data %>%
  mutate(
    metabolite = factor(metabolite, levels = metabolite_order),
    predictor_source = factor(
      predictor_source,
      levels = c("Supplement-derived nutrient", "Other dietary feature")
    )
  ) %>%
  arrange(metabolite, predictor_source)

median_r2 <- median(oof$oof_rsq[oof$metabolite %in% metabolite_order])

p <- ggplot(
  plot_data,
  aes(x = metabolite, y = scaled_variance_explained, fill = predictor_source)
) +
  geom_col(width = 1) +
  geom_hline(yintercept = median_r2, linetype = "dotted", linewidth = 0.45) +
  scale_fill_manual(
    values = c(
      "Supplement-derived nutrient" = "#D55E00",
      "Other dietary feature" = "#BDE8F5"
    ),
    breaks = c("Other dietary feature", "Supplement-derived nutrient")
  ) +
  scale_y_continuous(expand = c(0, 0)) +
  labs(
    x = "Metabolite",
    y = expression("Out-of-fold " * R^2),
    fill = "Diet predictor"
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    panel.grid = element_blank(),
    legend.position = "right",
    legend.key.height = grid::unit(0.45, "cm")
  )

ggsave(
  file.path("figures", "SuppFig_diet_lasso_supplement_contributions.png"),
  p, width = 8, height = 2.25, dpi = 600
)
ggsave(
  file.path("figures", "SuppFig_diet_lasso_supplement_contributions.pdf"),
  p, width = 8, height = 2.25, device = "pdf"
)

write_tsv(
  plot_data %>%
    mutate(metabolite = as.character(metabolite)) %>%
    arrange(match(metabolite, metabolite_order), predictor_source),
  file.path("figures", "SuppFig_diet_lasso_supplement_contributions_source_data.tsv")
)

cat("Metabolites plotted:", length(metabolite_order), "\n")
cat("Median out-of-fold R-squared:", median_r2, "\n")
