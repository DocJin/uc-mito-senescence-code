#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(ggplot2))

data <- read.delim(
  "outputs/coherence/MTHFD2_ME2_spearman.tsv",
  check.names = FALSE
)

bulk <- data[data$dataset %in% c(
  "GSE75214", "GSE87466", "GSE38713", "GSE193677"
), ]
bulk$group <- factor(
  bulk$group,
  levels = c("All discovery samples", "Control", "UC", "All participants")
)
p_bulk <- ggplot(
  bulk,
  aes(dataset, spearman_rho, color = group)
) +
  geom_hline(yintercept = 0, linetype = 2, color = "grey65") +
  geom_point(position = position_dodge(width = 0.55), size = 2.5) +
  scale_color_manual(
    values = c(
      `All discovery samples` = "#7A7A7A",
      Control = "#4E6E8E",
      UC = "#B24C57",
      `All participants` = "#5E8A66"
    )
  ) +
  labs(
    x = NULL,
    y = "Spearman rho",
    color = NULL,
    title = "A  Bulk MTHFD2-ME2 correlation",
    subtitle = "All-sample inverse correlation weakens within UC"
  ) +
  theme_classic(base_size = 10) +
  theme(axis.text.x = element_text(angle = 25, hjust = 1))

immune <- data[
  data$dataset == "GSE125527" & data$group == "All rectal donors",
]
p_immune <- ggplot(
  immune,
  aes(spearman_rho, reorder(n_label, spearman_rho))
) +
  geom_vline(xintercept = 0, linetype = 2, color = "grey65") +
  geom_segment(
    aes(x = 0, xend = spearman_rho, yend = reorder(n_label, spearman_rho)),
    color = "#C58B32",
    linewidth = 0.8
  ) +
  geom_point(color = "#C58B32", size = 2.8) +
  labs(
    x = "Spearman rho",
    y = NULL,
    title = "B  GSE125527 donor pseudobulk",
    subtitle = "No immune-cell correlation survives global BH correction"
  ) +
  theme_classic(base_size = 10)

ggsave(
  "outputs/figures/Figure13A_bulk_gene_pair_coherence.png",
  p_bulk,
  width = 5.2,
  height = 3.8,
  dpi = 220
)
ggsave(
  "outputs/figures/Figure13B_immune_gene_pair_coherence.png",
  p_immune,
  width = 4.2,
  height = 3.8,
  dpi = 220
)
cat("Wrote Figure 13 panels\n")
