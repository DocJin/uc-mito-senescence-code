#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) {
  stop("Usage: run_decision_curve.R <predictions> <outdir>")
}

predictions <- read.delim(
  args[[1L]],
  check.names = FALSE,
  fileEncoding = "UTF-8-BOM"
)
outdir <- args[[2L]]
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

suppressPackageStartupMessages(library(ggplot2))

thresholds <- seq(0.01, 0.80, by = 0.01)
rows <- list()
for (accession in unique(predictions$accession)) {
  data <- predictions[predictions$accession == accession, ]
  n <- nrow(data)
  prevalence <- mean(data$outcome)
  for (threshold in thresholds) {
    predicted_positive <- data$probability >= threshold
    true_positive <- sum(predicted_positive & data$outcome == 1)
    false_positive <- sum(predicted_positive & data$outcome == 0)
    weight <- threshold / (1 - threshold)
    model_net_benefit <- true_positive / n - false_positive / n * weight
    all_net_benefit <- prevalence - (1 - prevalence) * weight
    rows[[length(rows) + 1L]] <- data.frame(
      accession = accession,
      threshold = threshold,
      strategy = "Model",
      net_benefit = model_net_benefit
    )
    rows[[length(rows) + 1L]] <- data.frame(
      accession = accession,
      threshold = threshold,
      strategy = "Treat all",
      net_benefit = all_net_benefit
    )
    rows[[length(rows) + 1L]] <- data.frame(
      accession = accession,
      threshold = threshold,
      strategy = "Treat none",
      net_benefit = 0
    )
  }
}

curves <- do.call(rbind, rows)
write.table(
  curves,
  file = file.path(outdir, "decision_curve.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

plot <- ggplot(
  curves,
  aes(threshold, net_benefit, color = strategy, linetype = strategy)
) +
  geom_line(linewidth = 0.9) +
  facet_wrap(~accession, ncol = 1) +
  scale_x_continuous(labels = function(x) paste0(x * 100, "%")) +
  scale_color_manual(
    values = c(Model = "#B23A48", `Treat all` = "#5B5B5B", `Treat none` = "#9A9A9A")
  ) +
  labs(
    x = "Threshold probability",
    y = "Net benefit",
    color = NULL,
    linetype = NULL,
    title = "Decision-curve analysis for external cohorts"
  ) +
  theme_bw(base_size = 11)
ggsave(
  file.path(outdir, "Figure6B_decision_curves.png"),
  plot,
  width = 8,
  height = 8,
  dpi = 220
)

summary <- aggregate(net_benefit ~ accession + strategy, data = curves, FUN = max)
write.table(
  summary,
  file = file.path(outdir, "decision_curve_max.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
print(summary)
cat("Wrote decision curves to:", normalizePath(outdir), "\n")
