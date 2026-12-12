#!/usr/bin/env Rscript

dir.create("outputs/figures", recursive = TRUE, showWarnings = FALSE)

predictions <- read.delim(
  "outputs/model_validation/external_predictions_all.tsv",
  check.names = FALSE
)
names(predictions)[1] <- "accession"
metrics <- read.delim(
  "outputs/model_validation/external_validation_metrics_all.tsv",
  check.names = FALSE
)
names(metrics)[1] <- "accession"
decision <- read.delim(
  "outputs/model_validation/decision_curve.tsv",
  check.names = FALSE
)

cohort_order <- c("GSE193677", "GSE179285", "GSE16879")
cohort_col <- c(
  GSE193677 = "#2F6B8A",
  GSE179285 = "#B24C57",
  GSE16879 = "#628B48"
)

roc_curve <- function(outcome, probability) {
  thresholds <- sort(unique(c(1, probability, 0)), decreasing = TRUE)
  false_positive <- numeric(length(thresholds))
  true_positive <- numeric(length(thresholds))
  for (index in seq_along(thresholds)) {
    called <- probability >= thresholds[index]
    true_positive[index] <- sum(called & outcome == 1) / sum(outcome == 1)
    false_positive[index] <- sum(called & outcome == 0) / sum(outcome == 0)
  }
  order_index <- order(false_positive, true_positive)
  data.frame(
    false_positive = false_positive[order_index],
    true_positive = true_positive[order_index]
  )
}

plot_roc <- function() {
  plot(
    NA,
    xlim = c(0, 1),
    ylim = c(0, 1),
    xlab = "1 - specificity",
    ylab = "Sensitivity",
    main = "A  External discrimination",
    bty = "l",
    cex.main = 1.05
  )
  abline(0, 1, col = "grey75", lty = 2)
  for (accession in cohort_order) {
    rows <- predictions[predictions$accession == accession, ]
    curve <- roc_curve(rows$outcome, rows$probability)
    lines(
      curve$false_positive,
      curve$true_positive,
      col = cohort_col[[accession]],
      lwd = 2.2
    )
    metric <- metrics[metrics$accession == accession, ]
    legend_text <- paste0(
      accession,
      "  AUC ",
      sprintf("%.3f", metric$auc),
      " (",
      sprintf("%.3f", metric$auc_ci_lower),
      "-",
      sprintf("%.3f", metric$auc_ci_upper),
      ")"
    )
    legend(
      if (accession == "GSE16879") "bottomright" else "topright",
      legend = legend_text,
      col = cohort_col[[accession]],
      lwd = 2.2,
      bty = "n",
      cex = 0.72,
      inset = c(0.02, c(0.02, 0.10, 0.18)[match(accession, cohort_order)])
    )
  }
}

plot_calibration <- function() {
  plot(
    NA,
    xlim = c(0, 1),
    ylim = c(0, 1),
    xlab = "Predicted probability",
    ylab = "Observed outcome proportion",
    main = "B  Calibration",
    bty = "l",
    cex.main = 1.05
  )
  abline(0, 1, col = "grey65", lty = 2)
  for (accession in cohort_order) {
    rows <- predictions[predictions$accession == accession, ]
    number_of_bins <- if (nrow(rows) >= 200) 10 else 5
    breaks <- unique(quantile(
      rows$probability,
      probs = seq(0, 1, length.out = number_of_bins + 1),
      na.rm = TRUE
    ))
    if (length(breaks) < 3) {
      next
    }
    bin <- cut(rows$probability, breaks, include.lowest = TRUE)
    predicted <- tapply(rows$probability, bin, mean)
    observed <- tapply(rows$outcome, bin, mean)
    lines(
      predicted,
      observed,
      type = "b",
      pch = 21,
      bg = "white",
      col = cohort_col[[accession]],
      lwd = 1.8,
      cex = 1.0
    )
  }
  legend(
    "bottomright",
    legend = cohort_order,
    col = cohort_col[cohort_order],
    pch = 21,
    pt.bg = "white",
    lwd = 1.8,
    bty = "n",
    cex = 0.74
  )
}

plot_decision <- function() {
  plot(
    NA,
    xlim = c(0.05, 0.8),
    ylim = c(-0.05, max(decision$net_benefit[decision$strategy == "Model"])),
    xlab = "Threshold probability",
    ylab = "Net benefit",
    main = "C  Decision-curve analysis",
    bty = "l",
    cex.main = 1.05
  )
  abline(h = 0, col = "grey70", lty = 3)
  for (accession in cohort_order) {
    rows <- decision[
      decision$accession == accession & decision$strategy == "Model",
    ]
    rows <- rows[order(rows$threshold), ]
    lines(
      rows$threshold,
      rows$net_benefit,
      col = cohort_col[[accession]],
      lwd = 2.0
    )
    treat_all <- decision[
      decision$accession == accession & decision$strategy == "Treat all",
    ]
    treat_all <- treat_all[order(treat_all$threshold), ]
    lines(
      treat_all$threshold,
      treat_all$net_benefit,
      col = adjustcolor(cohort_col[[accession]], 0.55),
      lwd = 1.1,
      lty = 2
    )
  }
  legend(
    "topright",
    legend = c(
      cohort_order,
      "Dashed: treat all"
    ),
    col = c(cohort_col[cohort_order], "grey45"),
    lwd = c(rep(2.0, 3), 1.1),
    lty = c(rep(1, 3), 2),
    bty = "n",
    cex = 0.70
  )
}

plot_brier <- function() {
  metric_rows <- metrics[match(cohort_order, metrics$accession), ]
  values <- rbind(
    Model = metric_rows$brier,
    `Prevalence only` = metric_rows$brier_prevalence_baseline
  )
  barplot(
    values,
    beside = TRUE,
    col = c("#4F6573", "#C9B8A8"),
    border = NA,
    names.arg = cohort_order,
    ylab = "Brier score (lower is better)",
    main = "D  Probability accuracy",
    cex.main = 1.05,
    las = 1,
    ylim = c(0, max(values) * 1.15)
  )
  legend(
    "topleft",
    legend = rownames(values),
    fill = c("#4F6573", "#C9B8A8"),
    border = NA,
    bty = "n",
    cex = 0.72
  )
  text(
    as.vector(values),
    as.vector(values) + max(values) * 0.03,
    labels = sprintf("%.3f", as.vector(values)),
    cex = 0.66,
    col = "grey25"
  )
}

file_name <- "outputs/figures/Figure6_model_performance.png"
png(file_name, width = 2400, height = 1900, res = 240)
layout(matrix(c(1, 2, 3, 4), nrow = 2, byrow = TRUE))
par(
  family = "sans",
  mar = c(4.2, 4.8, 2.2, 1.0),
  cex.axis = 0.78,
  cex.lab = 0.88,
  mgp = c(2.5, 0.65, 0)
)
plot_roc()
plot_calibration()
plot_decision()
plot_brier()
dev.off()
cat("Wrote", file_name, "\n")
