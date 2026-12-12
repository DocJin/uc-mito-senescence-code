#!/usr/bin/env Rscript

dir.create("outputs/model_validation", recursive = TRUE, showWarnings = FALSE)

suppressPackageStartupMessages(library(pROC))

predictions <- read.delim(
  "outputs/model_validation/external_predictions_all.tsv",
  check.names = FALSE,
  fileEncoding = "UTF-8-BOM"
)
names(predictions)[1L] <- "accession"

rows <- list()
for (accession in unique(predictions$accession)) {
  data <- predictions[predictions$accession == accession, , drop = FALSE]
  outcome <- as.integer(data$outcome)

  roc_model <- roc(
    outcome,
    data$probability,
    levels = c(0, 1),
    direction = "<",
    quiet = TRUE
  )
  roc_mthfd2 <- roc(
    outcome,
    data$MTHFD2_z,
    levels = c(0, 1),
    direction = "<",
    quiet = TRUE
  )
  roc_me2 <- roc(
    outcome,
    -data$ME2_z,
    levels = c(0, 1),
    direction = "<",
    quiet = TRUE
  )
  roc_axis <- roc(
    outcome,
    data$MTHFD2_z - data$ME2_z,
    levels = c(0, 1),
    direction = "<",
    quiet = TRUE
  )

  rocs <- list(
    `Frozen L2 model` = roc_model,
    MTHFD2 = roc_mthfd2,
    `ME2 (inverted)` = roc_me2,
    `Equal-weight axis` = roc_axis
  )
  for (metric in names(rocs)) {
    current <- rocs[[metric]]
    ci <- ci.auc(current, method = "bootstrap", boot.n = 2000)
    delong_p <- NA_real_
    if (metric != "Frozen L2 model") {
      delong_p <- roc.test(
        roc_model,
        current,
        method = "delong"
      )$p.value
    }
    rows[[length(rows) + 1L]] <- data.frame(
      accession = accession,
      metric = metric,
      n = nrow(data),
      auc = as.numeric(auc(current)),
      auc_ci_lower = as.numeric(ci[1L]),
      auc_ci_upper = as.numeric(ci[3L]),
      delong_vs_frozen_model_p = delong_p
    )
  }
}

results <- do.call(rbind, rows)
write.table(
  results,
  "outputs/model_validation/model_component_comparison.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
print(results)
