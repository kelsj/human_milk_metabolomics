## KE Johnson et al. 2026. Maternal diet and genetics shape the human milk metabolome
## Supplementary Figure 8: LALBA expression versus alpha-linolenic acid

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
  library(ggplot2)
})

theme_set(theme_bw())

args <- commandArgs(trailingOnly = TRUE)
outdir <- if (length(args) >= 1L) args[[1]] else "figures"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

data_file <- function(filename) {
  project_path <- file.path("data", filename)
  staged_path <- file.path("..", "data_temp_remove", filename)
  if (file.exists(project_path)) project_path else staged_path
}

## Use the same covariate-adjusted inputs and sample alignment as Figure 3C.
tpm_1mo_resid <- readRDS(data_file("gene_expression_lasso_inputDat.rds"))
met_resid <- readRDS(data_file("milk_metabolomics_covarResiduals.rds"))
met_resid_matrix <- as.matrix(met_resid %>% dplyr::select(-randID))
rownames(met_resid_matrix) <- met_resid$randID
sample_ids <- colnames(tpm_1mo_resid)
met_resid_matrix <- met_resid_matrix[sample_ids, , drop = FALSE]
tpm_1mo_resid <- t(tpm_1mo_resid)

plot_dat <- tibble(
  randID = sample_ids,
  LALBA_expression_residual = tpm_1mo_resid[, "ENSG00000167531"],
  alpha_linolenic_acid_residual = met_resid_matrix[, "LINOLENATE"]
)

fit <- lm(
  alpha_linolenic_acid_residual ~ LALBA_expression_residual,
  data = plot_dat
)
fit_summary <- summary(fit)
lasso_model <- readRDS(
  "analysis/03_metabolites_vs_gene_expr/output/by_metabolite/0290_LINOLENATE.rds"
)
lasso_lalba <- lasso_model$feature_ve %>%
  filter(feature == "ENSG00000167531")
test_results <- tibble(
  n = nobs(fit),
  pairwise_beta = unname(coef(fit)[[2]]),
  pairwise_standard_error = unname(coef(fit_summary)[2, 2]),
  pairwise_r_squared = fit_summary$r.squared,
  pairwise_pearson_r = cor(
    plot_dat$LALBA_expression_residual,
    plot_dat$alpha_linolenic_acid_residual,
    use = "complete.obs"
  ),
  pairwise_p_value = unname(coef(fit_summary)[2, 4]),
  lasso_partial_r_squared = as.numeric(lasso_lalba$feat_r2),
  lasso_coefficient = as.numeric(lasso_lalba$feat_est),
  lasso_p_value = as.numeric(lasso_lalba$feat_p)
)

supp_fig_8 <- ggplot(
  plot_dat,
  aes(x = LALBA_expression_residual, y = alpha_linolenic_acid_residual)
) +
  geom_smooth(
    method = "lm", se = TRUE, color = "black", alpha = 0.2,
    linetype = "dotted", linewidth = 0.5
  ) +
  geom_point(color = "#4477AA", size = 1) +
  xlab(expression(italic(LALBA)~expression)) +
  ylab("Alpha-linolenic acid") +
  theme(panel.grid = element_blank())

ggsave(
  file.path(outdir, "SuppFig8.png"),
  supp_fig_8,
  width = 2.5,
  height = 2.5,
  dpi = 600,
  bg = "white"
)
ggsave(
  file.path(outdir, "SuppFig8.pdf"),
  supp_fig_8,
  width = 2.5,
  height = 2.5,
  device = grDevices::pdf,
  useDingbats = FALSE,
  bg = "white"
)

write.table(
  plot_dat,
  file.path(outdir, "SuppFig8_source_data.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
write.table(
  test_results,
  file.path(outdir, "SuppFig8_test_results.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

print(test_results)
