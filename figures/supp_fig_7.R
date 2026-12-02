## KE Johnson et al. 2026. Maternal diet and genetics shape the human milk metabolome
## Supplementary Figure 7: gene predictors of hydroxybutyrylcarnitine

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
  library(ggplot2)
  library(cowplot)
  library(AnnotationDbi)
  library(org.Hs.eg.db)
})

theme_set(theme_bw())

data_file <- function(filename) {
  project_path <- file.path("data", filename)
  staged_path <- file.path("..", "data_temp_remove", filename)
  if (file.exists(project_path)) project_path else staged_path
}

args <- commandArgs(trailingOnly = TRUE)
outdir <- if (length(args) >= 1L) args[[1]] else "figures"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

## Load model results and label the 15 stable gene predictors.
model <- readRDS(
  "analysis/03_metabolites_vs_gene_expr/output/by_metabolite/0258_HYDROXYBUTYRYLCARNITINE.rds"
)

feature_ve <- model$feature_ve %>%
  mutate(
    feat_r2 = as.numeric(feat_r2),
    feat_est = as.numeric(feat_est),
    feat_p = as.numeric(feat_p),
    gene = AnnotationDbi::mapIds(
      org.Hs.eg.db,
      keys = feature,
      keytype = "ENSEMBL",
      column = "SYMBOL",
      multiVals = "first"
    ),
    gene = if_else(is.na(gene), feature, gene)
  ) %>%
  arrange(feat_r2) %>%
  mutate(
    gene = factor(gene, levels = gene),
    highlight = if_else(as.character(gene) == "SERPINA3", "Top predictor", "Other predictors")
  )

## A: partial variance explained by each gene in the final multivariable model.
panel_a <- ggplot(feature_ve, aes(x = gene, y = feat_r2, fill = highlight)) +
  geom_col(width = 0.78) +
  coord_flip() +
  scale_x_discrete(labels = function(x) parse(text = paste0("italic(", x, ")"))) +
  scale_fill_manual(values = c("Other predictors" = "#BDE8F5", "Top predictor" = "#4477AA")) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.04))) +
  xlab(NULL) +
  ylab(expression("Partial " * R^2)) +
  theme(
    panel.grid = element_blank(),
    legend.position = "none",
    plot.margin = margin(t = 18, r = 5.5, b = 5.5, l = 5.5)
  )

## B: residualized SERPINA3 expression versus residualized hydroxybutyrylcarnitine.
tpm_1mo_resid <- readRDS(data_file("gene_expression_lasso_inputDat.rds"))
met_resid <- readRDS(data_file("milk_metabolomics_covarResiduals.rds"))
met_resid_matrix <- as.matrix(met_resid %>% dplyr::select(-randID))
rownames(met_resid_matrix) <- met_resid$randID
met_resid_matrix <- met_resid_matrix[colnames(tpm_1mo_resid), , drop = FALSE]
tpm_1mo_resid <- t(tpm_1mo_resid)

plot_dat <- tibble(
  gene_expression = tpm_1mo_resid[, "ENSG00000196136"],
  metabolite = met_resid_matrix[, "HYDROXYBUTYRYLCARNITINE"]
)

panel_b <- ggplot(plot_dat, aes(x = gene_expression, y = metabolite)) +
  geom_smooth(
    method = "lm", se = TRUE, color = "black", alpha = 0.2,
    linetype = "dotted", linewidth = 0.5
  ) +
  geom_point(color = "#4477AA", size = 1) +
  xlab(expression(italic(SERPINA3)~expression)) +
  ylab("Hydroxybutyrylcarnitine") +
  theme(
    panel.grid = element_blank(),
    plot.margin = margin(t = 18, r = 5.5, b = 5.5, l = 5.5)
  )

supp_fig_7 <- cowplot::plot_grid(
  panel_a,
  panel_b,
  labels = c("A", "B"),
  label_size = 12,
  label_x = c(0.17, 0.04),
  label_y = c(0.99, 0.99),
  hjust = 0,
  vjust = 1,
  rel_widths = c(1.12, 1)
)

ggsave(
  file.path(outdir, "SuppFig7.png"),
  supp_fig_7,
  width = 6.2,
  height = 3.25,
  dpi = 600,
  bg = "white"
)
ggsave(
  file.path(outdir, "SuppFig7.pdf"),
  supp_fig_7,
  width = 6.2,
  height = 3.25,
  device = grDevices::pdf,
  useDingbats = FALSE,
  bg = "white"
)

write.table(
  feature_ve %>%
    transmute(
      gene,
      ensembl_id = feature,
      partial_r2 = feat_r2,
      coefficient = feat_est,
      p_value = feat_p
    ) %>%
    arrange(desc(partial_r2)),
  file.path(outdir, "SuppFig7_source_data.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
