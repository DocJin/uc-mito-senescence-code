#!/usr/bin/env Rscript

predictions <- read.delim(
  "outputs/model_validation/external_predictions_all.tsv",
  check.names = FALSE,
  fileEncoding = "UTF-8-BOM"
)
names(predictions)[1L] <- "accession"

rows <- list()
for (accession in unique(predictions$accession)) {
  data <- predictions[predictions$accession == accession, , drop = FALSE]
  fit <- glm(
    outcome ~ linear_predictor,
    data = data,
    family = binomial()
  )
  coefficients <- coef(fit)
  rows[[length(rows) + 1L]] <- data.frame(
    accession = accession,
    n = nrow(data),
    calibration_intercept = unname(coefficients[["(Intercept)"]]),
    calibration_slope = unname(coefficients[["linear_predictor"]])
  )
}

results <- do.call(rbind, rows)
write.table(
  results,
  "outputs/model_validation/external_calibration.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
print(results)
