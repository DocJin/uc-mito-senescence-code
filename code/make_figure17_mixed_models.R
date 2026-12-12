#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(ggplot2))

data <- read.delim(
  "outputs/gse193677_mixed/mixed_model_results.tsv",
  check.names = FALSE
)
data <- data[
  data$model == "Patient random intercept + region + age + sex",
]
data$metric_label <- factor(
  data$metric,
  levels = c("MTHFD2_log2_cpm", "ME2_log2_cpm", "axis", "model_score"),
  labels = c("MTHFD2", "ME2", "MTHFD2 - ME2", "Frozen model score")
)
data$scale <- ifelse(
  data$metric %in% c("MTHFD2_log2_cpm", "ME2_log2_cpm"),
  "Gene log2 CPM",
  "Standardized composite"
)

plot <- ggplot(data, aes(estimate, metric_label, color = metric_label)) +
  geom_vline(xintercept = 0, linetype = 2, color = "grey65") +
  geom_errorbarh(
    aes(xmin = ci_lower, xmax = ci_upper),
    height = 0.18,
    linewidth = 0.8
  ) +
  geom_point(size = 2.8) +
  facet_wrap(~scale, scales = "free_x", nrow = 1) +
  scale_color_manual(
    values = c(
      MTHFD2 = "#B24C57",
      ME2 = "#4E6E8E",
      `MTHFD2 - ME2` = "#5E8A66",
      `Frozen model score` = "#C58B32"
    )
  ) +
  labs(
    x = "UC - control estimate with 95% CI",
    y = NULL,
    color = NULL,
    title = "GSE193677 repeated-biopsy mixed models",
    subtitle = "Patient random intercept, colon region, age, and sex adjustment"
  ) +
  theme_classic(base_size = 10) +
  theme(legend.position = "bottom")

ggsave(
  "outputs/figures/Figure17_GSE193677_mixed_models.png",
  plot,
  width = 8.2,
  height = 4.7,
  dpi = 220
)
cat("Wrote Figure17_GSE193677_mixed_models.png\n")
