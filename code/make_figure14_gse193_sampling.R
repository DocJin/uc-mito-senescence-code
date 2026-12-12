#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(ggplot2))

random <- read.delim(
  "outputs/gse193677_sampling/random_biopsy_auc.tsv",
  check.names = FALSE
)
summary_table <- read.delim(
  "outputs/gse193677_sampling/sampling_sensitivity_summary.tsv",
  check.names = FALSE
)
current <- summary_table$auc[summary_table$analysis ==
  "Primary one-biopsy-per-participant"]
mean_average <- summary_table$auc[summary_table$analysis ==
  "Mean of all colon biopsies per participant"]

plot <- ggplot(random, aes(auc)) +
  geom_histogram(
    bins = 35,
    fill = "#9DB5C4",
    color = "white",
    linewidth = 0.3
  ) +
  geom_vline(xintercept = current, color = "#B24C57", linewidth = 1.2) +
  geom_vline(xintercept = mean_average, color = "#5E8A66", linewidth = 1.2,
             linetype = 2) +
  annotate(
    "text",
    x = current,
    y = Inf,
    label = "Primary selection",
    color = "#B24C57",
    vjust = 1.4,
    hjust = 1.05,
    size = 3
  ) +
  annotate(
    "text",
    x = mean_average,
    y = Inf,
    label = "All-biopsy mean",
    color = "#5E8A66",
    vjust = 2.7,
    hjust = -0.05,
    size = 3
  ) +
  labs(
    x = "AUC under random one-biopsy selection",
    y = "Iterations",
    title = "GSE193677 sampling sensitivity",
    subtitle = "1,000 random one-biopsy draws across participants"
  ) +
  theme_classic(base_size = 11)

ggsave(
  "outputs/figures/Figure14_GSE193677_sampling_sensitivity.png",
  plot,
  width = 6.5,
  height = 4.2,
  dpi = 220
)
cat("Wrote Figure14_GSE193677_sampling_sensitivity.png\n")
