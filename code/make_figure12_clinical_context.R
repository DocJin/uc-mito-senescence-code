#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(ggplot2))

dir.create("outputs/figures", recursive = TRUE, showWarnings = FALSE)

adjusted <- read.delim(
  "outputs/clinical_covariates/GSE38713_age_sex_adjustment.tsv",
  check.names = FALSE
)
adjusted$metric <- factor(
  adjusted$metric,
  levels = c("MTHFD2", "ME2", "axis")
)
p_a <- ggplot(
  adjusted,
  aes(adjusted_estimate, metric, color = metric)
) +
  geom_vline(xintercept = 0, linetype = 2, color = "grey65") +
  geom_errorbarh(
    aes(xmin = adjusted_ci_lower, xmax = adjusted_ci_upper),
    height = 0.18,
    linewidth = 0.8
  ) +
  geom_point(size = 2.5) +
  scale_color_manual(
    values = c(MTHFD2 = "#B24C57", ME2 = "#4E6E8E", axis = "#5E8A66")
  ) +
  labs(
    x = "UC - control effect after age/sex adjustment",
    y = NULL,
    title = "A  GSE38713 covariate-adjusted effects",
    subtitle = "Linear-model coefficient with 95% CI"
  ) +
  theme_classic(base_size = 10) +
  theme(legend.position = "none")

uc <- read.delim(
  "outputs/clinical_covariates/GSE193677_uc_clinical_values.tsv",
  check.names = FALSE,
  fileEncoding = "UTF-8-BOM"
)
uc$mayo <- suppressWarnings(as.numeric(uc$ibdmesuc_mayo_score))
uc$crp <- suppressWarnings(as.numeric(uc$crp_jjmgl_log2))
uc$endo <- factor(
  uc$ibd_endoseverity_4levels,
  levels = c("Inactive", "Mild", "Moderate", "Severe")
)

p_b <- ggplot(
  uc[!is.na(uc$endo), ],
  aes(endo, axis, fill = endo)
) +
  geom_boxplot(outlier.shape = NA, alpha = 0.7) +
  geom_jitter(width = 0.16, size = 0.7, alpha = 0.35) +
  scale_fill_manual(
    values = c(
      Inactive = "#AEBBC5",
      Mild = "#8BB2A3",
      Moderate = "#D3A45E",
      Severe = "#B24C57"
    )
  ) +
  labs(
    x = "Endoscopic severity",
    y = "MTHFD2 - ME2 log2 CPM",
    title = "B  GSE193677 within-UC endoscopy",
    subtitle = "Spearman rho = 0.310; P = 8.20e-10"
  ) +
  theme_classic(base_size = 10) +
  theme(legend.position = "none")

p_c <- ggplot(uc[!is.na(uc$mayo), ], aes(mayo, axis)) +
  geom_jitter(width = 0.12, height = 0, size = 0.8, alpha = 0.35) +
  geom_smooth(method = "lm", formula = y ~ x, color = "#B24C57", fill = "#E6B7BD") +
  labs(
    x = "Mayo endoscopic score",
    y = "MTHFD2 - ME2 log2 CPM",
    title = "C  Mayo score association",
    subtitle = "Spearman rho = 0.310; P = 8.20e-10"
  ) +
  theme_classic(base_size = 10)

p_d <- ggplot(uc[!is.na(uc$crp), ], aes(crp, axis)) +
  geom_point(size = 0.8, alpha = 0.35) +
  geom_smooth(method = "lm", formula = y ~ x, color = "#4E6E8E", fill = "#B9CDD9") +
  labs(
    x = "log2 CRP",
    y = "MTHFD2 - ME2 log2 CPM",
    title = "D  CRP association",
    subtitle = "Spearman rho = 0.189; P = 3.13e-4"
  ) +
  theme_classic(base_size = 10)

ggsave(
  "outputs/figures/Figure12A_covariate_adjustment.png",
  p_a,
  width = 4.5,
  height = 3.5,
  dpi = 220
)
ggsave(
  "outputs/figures/Figure12B_endoscopy_severity.png",
  p_b,
  width = 4.5,
  height = 3.5,
  dpi = 220
)
ggsave(
  "outputs/figures/Figure12C_mayo_association.png",
  p_c,
  width = 4.5,
  height = 3.5,
  dpi = 220
)
ggsave(
  "outputs/figures/Figure12D_crp_association.png",
  p_d,
  width = 4.5,
  height = 3.5,
  dpi = 220
)
cat("Wrote Figure 12 panels\n")
