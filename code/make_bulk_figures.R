#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(ggplot2)
  library(pROC)
})

dir.create("outputs/figures", recursive = TRUE, showWarnings = FALSE)

meta <- read.delim(
  "outputs/discovery/discovery_meta_analysis.tsv",
  check.names = FALSE
)
candidate <- read.delim(
  "outputs/candidate_space/candidate_genes_with_meta.tsv",
  check.names = FALSE
)
msr <- candidate$gene[candidate$metadeg == TRUE]

meta$class <- "Not significant"
meta$class[meta$fdr < 0.05 & abs(meta$meta_logFC) > 0.5] <- "Other DEG"
meta$class[meta$gene %in% msr] <- "MSR-DEG"
meta$class <- factor(
  meta$class,
  levels = c("Not significant", "Other DEG", "MSR-DEG")
)
label_genes <- unique(c("MTHFD2", "ME2", msr))
labels <- meta[meta$gene %in% label_genes, ]

volcano <- ggplot(meta, aes(meta_logFC, -log10(fdr), color = class)) +
  geom_point(size = 0.9, alpha = 0.55) +
  geom_point(
    data = labels,
    size = 2.2,
    shape = 21,
    fill = "white",
    stroke = 0.8
  ) +
  geom_vline(xintercept = c(-0.5, 0.5), linetype = "dashed", color = "grey55") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey55") +
  geom_text(
    data = labels,
    aes(label = gene),
    color = "black",
    size = 3,
    nudge_y = 0.8,
    check_overlap = TRUE
  ) +
  scale_color_manual(
    values = c(
      "Not significant" = "grey75",
      "Other DEG" = "#A7C7E7",
      "MSR-DEG" = "#C43C39"
    )
  ) +
  labs(
    x = "Random-effects meta log2 fold change",
    y = "-log10(BH FDR)",
    color = NULL,
    title = "Mucosal UC-Control Meta-analysis",
    subtitle = "MSR-DEG: FDR < 0.05 and |meta-logFC| > 0.5"
  ) +
  theme_classic(base_size = 12)
ggsave(
  "outputs/figures/Figure3A_meta_volcano.png",
  volcano,
  width = 8,
  height = 6,
  dpi = 220
)

effects <- read.delim(
  "outputs/discovery/discovery_effects_wide.tsv",
  check.names = FALSE
)
cohorts <- c("GSE75214", "GSE87466", "GSE38713")
forest_rows <- list()
for (gene in c("MTHFD2", "ME2")) {
  row <- effects[effects$gene == gene, ]
  for (cohort in cohorts) {
    logfc <- as.numeric(row[[paste0(cohort, "_logFC")]])
    se <- as.numeric(row[[paste0(cohort, "_se")]])
    forest_rows[[length(forest_rows) + 1L]] <- data.frame(
      gene = gene,
      cohort = cohort,
      logFC = logfc,
      lower = logfc - 1.96 * se,
      upper = logfc + 1.96 * se
    )
  }
}
forest <- do.call(rbind, forest_rows)

forest_plot <- ggplot(forest, aes(logFC, cohort, color = gene)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  geom_errorbarh(aes(xmin = lower, xmax = upper), height = 0.18) +
  geom_point(size = 2.4) +
  facet_wrap(~gene, ncol = 2) +
  scale_color_manual(values = c(MTHFD2 = "#B23A48", ME2 = "#276FBF")) +
  labs(
    x = "UC minus control log2 fold change",
    y = NULL,
    title = "MTHFD2 and ME2 show consistent directions"
  ) +
  theme_classic(base_size = 12) +
  theme(legend.position = "none")
ggsave(
  "outputs/figures/Figure3B_MTHFD2_ME2_cohort_effects.png",
  forest_plot,
  width = 9,
  height = 4.2,
  dpi = 220
)

stability <- read.delim(
  "outputs/stability/stability_selection.tsv",
  check.names = FALSE
)
stability <- head(stability, 20)
stability$gene <- factor(stability$gene, levels = rev(stability$gene))
stability$focus <- stability$gene %in% c("MTHFD2", "ME2")

stability_plot <- ggplot(
  stability,
  aes(consensus_frequency, gene, fill = focus)
) +
  geom_col(width = 0.72) +
  geom_vline(xintercept = 0.8, linetype = "dashed", color = "#C43C39") +
  scale_fill_manual(values = c(`FALSE` = "grey65", `TRUE` = "#C43C39")) +
  scale_x_continuous(labels = function(x) paste0(x * 100, "%"), limits = c(0, 1)) +
  labs(
    x = "Consensus-selection frequency",
    y = NULL,
    title = "Bootstrap stability selection",
    subtitle = "Dashed line: prespecified 80% threshold"
  ) +
  theme_classic(base_size = 12) +
  theme(legend.position = "none")
ggsave(
  "outputs/figures/Figure4_stability_selection.png",
  stability_plot,
  width = 7,
  height = 7,
  dpi = 220
)

prediction_file <- "outputs/model_validation/external_predictions_all.tsv"
if (!file.exists(prediction_file)) {
  prediction_file <- "outputs/model_validation/external_predictions.tsv"
}
predictions <- read.delim(
  prediction_file,
  check.names = FALSE,
  fileEncoding = "UTF-8-BOM"
)
metrics_file <- "outputs/model_validation/external_validation_metrics_all.tsv"
if (!file.exists(metrics_file)) {
  metrics_file <- "outputs/model_validation/external_validation_metrics.tsv"
}
metrics <- read.delim(
  metrics_file,
  check.names = FALSE,
  fileEncoding = "UTF-8-BOM"
)
roc_rows <- list()
for (accession in unique(predictions$accession)) {
  data <- predictions[predictions$accession == accession, ]
  roc_object <- roc(
    data$outcome,
    data$probability,
    levels = c(0, 1),
    direction = "<",
    quiet = TRUE
  )
  curve <- data.frame(
    accession = accession,
    fpr = 1 - roc_object$specificities,
    tpr = roc_object$sensitivities
  )
  auc_value <- metrics$auc[metrics$accession == accession]
  curve$label <- sprintf("%s: AUC %.3f", accession, auc_value)
  roc_rows[[accession]] <- curve
}
roc_data <- do.call(rbind, roc_rows)

roc_plot <- ggplot(roc_data, aes(fpr, tpr, color = label)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey60") +
  geom_path(linewidth = 1) +
  coord_equal() +
  scale_x_continuous(labels = function(x) sprintf("%.0f%%", x * 100)) +
  scale_y_continuous(labels = function(x) sprintf("%.0f%%", x * 100)) +
  labs(
    x = "False-positive rate",
    y = "True-positive rate",
    color = NULL,
    title = "Fixed MTHFD2-ME2 model"
  ) +
  theme_classic(base_size = 12)
ggsave(
  "outputs/figures/Figure6_external_ROC.png",
  roc_plot,
  width = 7,
  height = 5.5,
  dpi = 220
)

composition <- read.delim(
  "outputs/single_cell/GSE125527_composition_tests.tsv",
  check.names = FALSE
)
composition_long <- rbind(
  data.frame(
    cell_type = composition$cell_type,
    group = "UC",
    proportion = composition$case_mean
  ),
  data.frame(
    cell_type = composition$cell_type,
    group = "Control",
    proportion = composition$control_mean
  )
)
composition_long$group <- factor(composition_long$group, levels = c("Control", "UC"))

composition_plot <- ggplot(
  composition_long,
  aes(cell_type, proportion, fill = group)
) +
  geom_col(position = position_dodge(width = 0.75), width = 0.68) +
  scale_fill_manual(values = c(Control = "#6C8EBF", UC = "#B23A48")) +
  scale_y_continuous(labels = function(x) paste0(x * 100, "%")) +
  labs(
    x = NULL,
    y = "Mean proportion within CD45+ cells",
    fill = NULL,
    title = "GSE125527 rectal immune composition",
    subtitle = "No BH-adjusted comparison reached significance"
  ) +
  theme_classic(base_size = 12)
ggsave(
  "outputs/figures/Figure8A_GSE125527_composition.png",
  composition_plot,
  width = 7,
  height = 4.5,
  dpi = 220
)

cat("Figures written to outputs/figures\n")
