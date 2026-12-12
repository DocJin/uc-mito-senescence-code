#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(ggplot2))
dir.create("outputs/single_cell", recursive = TRUE, showWarnings = FALSE)

complete_116 <- file.exists("outputs/single_cell/GSE116222_sample_pseudobulk.tsv")
complete_125 <- file.exists("outputs/single_cell/GSE125527_target_celltype_tests.tsv")
suffix <- if (complete_116 && complete_125) "" else "_prefix"
status_text <- if (nzchar(suffix)) {
  "Preliminary prefix analysis; results require full-matrix confirmation"
} else {
  "Complete single-cell matrices; donor-level pseudobulk"
}

gse116 <- read.delim(
  paste0("outputs/single_cell/GSE116222_sample_pseudobulk", suffix, ".tsv"),
  check.names = FALSE
)
gse116$experiment <- substr(gse116$sample_id, 1, 1)
gse116$condition <- factor(
  gse116$condition,
  levels = c("Healthy", "UC_non_inflamed", "UC_inflamed"),
  labels = c("Healthy", "UC non-inflamed", "UC inflamed")
)

p116 <- ggplot(
  gse116,
  aes(condition, MTHFD2_log1p_cp10k, group = experiment, color = experiment)
) +
  stat_summary(
    fun = mean,
    geom = "crossbar",
    width = 0.58,
    color = "grey35",
    linewidth = 0.5,
    alpha = 0.5
  ) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2.5) +
  labs(
    x = NULL,
    y = "MTHFD2 log1p(CP10K), partial-gene prefix",
    color = "Experiment",
    title = "GSE116222 epithelial pseudobulk",
    subtitle = status_text
  ) +
  theme_classic(base_size = 11)

ggsave(
  paste0("outputs/single_cell/Figure8B_GSE116222_MTHFD2", suffix, ".png"),
  p116,
  width = 7,
  height = 4.5,
  dpi = 220
)

tests <- read.delim(
  paste0(
    "outputs/single_cell/GSE125527_target_celltype_tests",
    suffix,
    ".tsv"
  ),
  check.names = FALSE
)
mthfd2 <- tests[tests$gene == "MTHFD2", ]
long <- rbind(
  data.frame(
    cell_type = mthfd2$cell_type,
    group = "UC",
    value = mthfd2$case_mean
  ),
  data.frame(
    cell_type = mthfd2$cell_type,
    group = "Control",
    value = mthfd2$control_mean
  )
)
long$group <- factor(long$group, levels = c("Control", "UC"))

p125 <- ggplot(long, aes(cell_type, value, fill = group)) +
  geom_col(position = position_dodge(width = 0.72), width = 0.66) +
  scale_fill_manual(values = c(Control = "#6C8EBF", UC = "#B23A48")) +
  labs(
    x = NULL,
    y = "Mean pseudobulk MTHFD2 log1p(CP10K)",
    fill = NULL,
    title = "GSE125527 rectal immune cells",
    subtitle = status_text
  ) +
  theme_classic(base_size = 11)

ggsave(
  paste0("outputs/single_cell/Figure8A_GSE125527_MTHFD2", suffix, ".png"),
  p125,
  width = 7,
  height = 4.5,
  dpi = 220
)

axis <- read.delim(
  paste0("outputs/single_cell/GSE125527_axis_tests", suffix, ".tsv"),
  check.names = FALSE
)
axis$direction <- ifelse(axis$mean_difference > 0, "Higher in UC", "Lower in UC")
paxis <- ggplot(
  axis,
  aes(mean_difference, reorder(cell_type, mean_difference), fill = direction)
) +
  geom_col(width = 0.7) +
  geom_vline(xintercept = 0, color = "grey40") +
  scale_fill_manual(values = c(`Higher in UC` = "#B23A48", `Lower in UC` = "#276FBF")) +
  labs(
    x = "UC - control pseudobulk MTHFD2 - ME2 score",
    y = NULL,
    fill = NULL,
    title = "GSE125527 rectal MTHFD2-ME2 axis",
    subtitle = status_text
  ) +
  theme_classic(base_size = 11)
ggsave(
  paste0("outputs/single_cell/Figure8C_GSE125527_axis", suffix, ".png"),
  paxis,
  width = 7,
  height = 4.2,
  dpi = 220
)

cat("Wrote single-cell figures\n")
