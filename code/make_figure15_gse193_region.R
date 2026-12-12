#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(ggplot2))

regions <- read.delim(
  "outputs/gse193677_region/region_sensitivity.tsv",
  check.names = FALSE
)
regions$region <- factor(
  regions$region,
  levels = regions$region[order(regions$participants)]
)

plot <- ggplot(regions, aes(auc, region)) +
  geom_vline(xintercept = 0.5, linetype = 2, color = "grey65") +
  geom_point(aes(size = participants, color = control), alpha = 0.85) +
  scale_size_continuous(range = c(1.5, 6)) +
  scale_color_gradient(low = "#D5D9DC", high = "#B24C57") +
  scale_x_continuous(limits = c(0.3, 1), breaks = seq(0.4, 1, 0.1)) +
  labs(
    x = "AUC using participant-region pseudobulk",
    y = NULL,
    size = "Participants",
    color = "Controls",
    title = "GSE193677 regional transport",
    subtitle = "Rectum dominates the primary selected set; non-rectal estimates have sparse controls"
  ) +
  theme_classic(base_size = 11)

ggsave(
  "outputs/figures/Figure15_GSE193677_region_sensitivity.png",
  plot,
  width = 6.5,
  height = 4.4,
  dpi = 220
)
cat("Wrote Figure15_GSE193677_region_sensitivity.png\n")
