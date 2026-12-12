#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(ggplot2))

data <- read.delim(
  "outputs/model_validation/model_component_comparison.tsv",
  check.names = FALSE
)
data$metric <- factor(
  data$metric,
  levels = c(
    "Frozen L2 model",
    "MTHFD2",
    "ME2 (inverted)",
    "Equal-weight axis"
  )
)
data$cohort_label <- paste0(data$accession, " (n=", data$n, ")")
data$cohort_label <- factor(
  data$cohort_label,
  levels = unique(data$cohort_label)
)

plot <- ggplot(
  data,
  aes(auc, metric, color = metric)
) +
  geom_vline(xintercept = 0.5, linetype = 2, color = "grey60") +
  geom_errorbarh(
    aes(xmin = auc_ci_lower, xmax = auc_ci_upper),
    height = 0.22,
    linewidth = 0.8
  ) +
  geom_point(size = 2.4) +
  facet_wrap(~cohort_label, nrow = 1) +
  scale_x_continuous(limits = c(0.35, 1), breaks = seq(0.4, 1, 0.1)) +
  scale_color_manual(
    values = c(
      `Frozen L2 model` = "#B24C57",
      MTHFD2 = "#4E6E8E",
      `ME2 (inverted)` = "#C58B32",
      `Equal-weight axis` = "#5E8A66"
    )
  ) +
  labs(
    x = "External AUC (95% CI)",
    y = NULL,
    color = NULL,
    title = "Model component ablation",
    subtitle = "No retraining or recalibration; DeLong tests compare each component with the frozen model"
  ) +
  theme_bw(base_size = 11) +
  theme(
    strip.background = element_rect(fill = "#E9EEF1", color = NA),
    panel.grid.minor = element_blank(),
    legend.position = "bottom"
  )

ggsave(
  "outputs/figures/Figure10_model_component_comparison.png",
  plot,
  width = 9.5,
  height = 4.8,
  dpi = 220
)
cat("Wrote Figure10_model_component_comparison.png\n")
