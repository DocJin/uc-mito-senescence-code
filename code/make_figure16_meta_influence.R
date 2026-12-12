#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(ggplot2))

results <- read.delim(
  "outputs/meta_influence/MSR_DEG_meta_influence.tsv",
  check.names = FALSE
)
random <- results[results$method == "DL", ]
random$scenario <- ifelse(
  random$analysis == "Full",
  "Full meta-analysis",
  paste("Without", random$left_out)
)

plot <- ggplot(
  random,
  aes(estimate, gene, color = scenario)
) +
  geom_vline(xintercept = 0, linetype = 2, color = "grey65") +
  geom_errorbarh(
    aes(xmin = ci_lower, xmax = ci_upper),
    height = 0.18,
    position = position_dodge(width = 0.65),
    linewidth = 0.6
  ) +
  geom_point(
    position = position_dodge(width = 0.65),
    size = 2.1
  ) +
  labs(
    x = "Random-effects meta-analysis logFC",
    y = NULL,
    color = "Analysis",
    title = "Leave-one-cohort-out meta-analysis",
    subtitle = "All eight MSR-DEGs retain their direction in every reduced analysis"
  ) +
  theme_classic(base_size = 10) +
  theme(legend.position = "bottom")

ggsave(
  "outputs/figures/Figure16_meta_influence.png",
  plot,
  width = 8.5,
  height = 5.2,
  dpi = 220
)
cat("Wrote Figure16_meta_influence.png\n")
