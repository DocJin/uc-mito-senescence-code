#!/usr/bin/env Rscript

dir.create("outputs/meta_influence", recursive = TRUE, showWarnings = FALSE)
suppressPackageStartupMessages(library(metafor))

genes <- c("CAT", "COX5B", "ME2", "MTHFD2", "NBR1", "PINK1", "SOD2", "UCP2")
cohorts <- c("GSE75214", "GSE87466", "GSE38713")

cohort_data <- list()
for (accession in cohorts) {
  data <- read.delim(
    file.path("outputs/discovery", paste0(accession, "_limma.tsv")),
    check.names = FALSE
  )
  data <- data[data$gene %in% genes, c("gene", "logFC", "se")]
  data$cohort <- accession
  cohort_data[[accession]] <- data
}
effects <- do.call(rbind, cohort_data)

fit_row <- function(data, gene, analysis, left_out, method) {
  fit <- rma.uni(
    yi = data$logFC,
    sei = data$se,
    method = method,
    test = "z"
  )
  data.frame(
    gene = gene,
    analysis = analysis,
    left_out = left_out,
    method = method,
    studies = nrow(data),
    estimate = as.numeric(fit$beta),
    std_error = fit$se,
    ci_lower = fit$ci.lb,
    ci_upper = fit$ci.ub,
    p_value = fit$pval,
    tau2 = fit$tau2,
    I2 = fit$I2,
    Q = fit$QE,
    Q_p = fit$QEp
  )
}

rows <- list()
for (gene in genes) {
  data <- effects[effects$gene == gene, ]
  full_random <- fit_row(data, gene, "Full", "None", "DL")
  full_fixed <- fit_row(data, gene, "Full", "None", "FE")
  full_prediction <- predict(
    rma.uni(yi = data$logFC, sei = data$se, method = "DL", test = "z")
  )
  full_random$prediction_lower <- full_prediction$pi.lb
  full_random$prediction_upper <- full_prediction$pi.ub
  full_fixed$prediction_lower <- NA_real_
  full_fixed$prediction_upper <- NA_real_
  full_random$relative_change_from_full <- NA_real_
  full_fixed$relative_change_from_full <- NA_real_
  rows[[length(rows) + 1L]] <- full_random
  rows[[length(rows) + 1L]] <- full_fixed

  full_estimate <- full_random$estimate
  for (left_out in cohorts) {
    reduced <- data[data$cohort != left_out, ]
    random_row <- fit_row(
      reduced,
      gene,
      "Leave-one-cohort-out",
      left_out,
      "DL"
    )
    fixed_row <- fit_row(
      reduced,
      gene,
      "Leave-one-cohort-out",
      left_out,
      "FE"
    )
    random_row$prediction_lower <- NA_real_
    random_row$prediction_upper <- NA_real_
    fixed_row$prediction_lower <- NA_real_
    fixed_row$prediction_upper <- NA_real_
    random_row$relative_change_from_full <- (
      random_row$estimate - full_estimate
    ) / abs(full_estimate)
    fixed_row$relative_change_from_full <- (
      fixed_row$estimate - full_estimate
    ) / abs(full_estimate)
    rows[[length(rows) + 1L]] <- random_row
    rows[[length(rows) + 1L]] <- fixed_row
  }
}

results <- do.call(rbind, rows)
results$relative_change_from_full[
  results$analysis == "Full"
] <- 0
write.table(
  results,
  "outputs/meta_influence/MSR_DEG_meta_influence.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

summary_rows <- list()
for (gene in genes) {
  full <- results[
    results$gene == gene &
      results$analysis == "Full" &
      results$method == "DL",
  ]
  loo <- results[
    results$gene == gene &
      results$analysis == "Leave-one-cohort-out" &
      results$method == "DL",
  ]
  summary_rows[[length(summary_rows) + 1L]] <- data.frame(
    gene = gene,
    full_estimate = full$estimate,
    full_ci_lower = full$ci_lower,
    full_ci_upper = full$ci_upper,
    full_I2 = full$I2,
    prediction_lower = full$prediction_lower,
    prediction_upper = full$prediction_upper,
    minimum_loo_estimate = min(loo$estimate),
    maximum_loo_estimate = max(loo$estimate),
    maximum_abs_relative_change = max(abs(loo$relative_change_from_full)),
    all_loo_same_direction = all(sign(loo$estimate) == sign(full$estimate)),
    most_influential_cohort = loo$left_out[
      which.max(abs(loo$relative_change_from_full))
    ]
  )
}
summary <- do.call(rbind, summary_rows)
write.table(
  summary,
  "outputs/meta_influence/MSR_DEG_meta_influence_summary.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
print(summary)
