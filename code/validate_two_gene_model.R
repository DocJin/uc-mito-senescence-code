#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) {
  stop(
    "Usage: validate_two_gene_model.R ",
    "<processed-dir> <selection-file> <outdir>"
  )
}

processed_dir <- normalizePath(args[[1L]], mustWork = TRUE)
selection_file <- normalizePath(args[[2L]], mustWork = TRUE)
outdir <- args[[3L]]
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

suppressPackageStartupMessages({
  library(glmnet)
  library(pROC)
})

selection <- read.delim(
  selection_file,
  check.names = FALSE,
  fileEncoding = "UTF-8-BOM"
)
selection <- selection[toupper(selection$included) == "TRUE", , drop = FALSE]
genes <- c("MTHFD2", "ME2")

read_genes <- function(accession) {
  path <- file.path(processed_dir, paste0(accession, "_gene_expression.tsv.gz"))
  data <- read.delim(gzfile(path), check.names = FALSE)
  matrix <- as.matrix(data[match(genes, data[[1L]]), -1L, drop = FALSE])
  storage.mode(matrix) <- "double"
  rownames(matrix) <- genes
  colnames(matrix) <- names(data)[-1L]
  matrix
}

standardize_by_cohort <- function(accession, matrix) {
  samples <- selection$gsm[
    selection$accession == accession & toupper(selection$included) == "TRUE"
  ]
  values <- matrix[, samples, drop = FALSE]
  centered <- t(scale(t(values), center = TRUE, scale = TRUE))
  centered
}

discovery_cohorts <- c("GSE75214", "GSE87466", "GSE38713")
training_parts <- lapply(discovery_cohorts, function(accession) {
  standardize_by_cohort(accession, read_genes(accession))
})
training <- do.call(cbind, training_parts)
training_meta <- selection[
  selection$accession %in% discovery_cohorts &
    selection$analysis_role == "discovery",
  ,
  drop = FALSE
]
training_meta <- training_meta[match(colnames(training), training_meta$gsm), ]
stopifnot(!anyNA(training_meta$gsm))
y <- ifelse(training_meta$diagnosis == "UC", 1, 0)

set.seed(20261212)
folds <- 10
foldid <- integer(length(y))
for (class_value in c(0, 1)) {
  index <- which(y == class_value)
  foldid[index] <- sample(rep(seq_len(folds), length.out = length(index)))
}

cv_fit <- cv.glmnet(
  x = t(training),
  y = y,
  family = "binomial",
  alpha = 0,
  standardize = FALSE,
  foldid = foldid,
  type.measure = "deviance"
)
fit <- glmnet(
  x = t(training),
  y = y,
  family = "binomial",
  alpha = 0,
  standardize = FALSE,
  lambda = cv_fit$lambda.min
)
coefficients <- as.matrix(coef(fit))[, 1L]
names(coefficients) <- rownames(as.matrix(coef(fit)))

metric_rows <- list()
prediction_rows <- list()
external_cohorts <- c("GSE179285", "GSE16879")

for (accession in external_cohorts) {
  matrix <- read_genes(accession)
  meta <- selection[
    selection$accession == accession &
      selection$analysis_role == "external_validation",
    ,
    drop = FALSE
  ]
  matrix <- matrix[, meta$gsm, drop = FALSE]
  matrix <- t(scale(t(matrix), center = TRUE, scale = TRUE))
  linear_predictor <- coefficients[["(Intercept)"]] +
    coefficients[["MTHFD2"]] * matrix["MTHFD2", ] +
    coefficients[["ME2"]] * matrix["ME2", ]
  probability <- plogis(linear_predictor)
  outcome <- ifelse(meta$diagnosis == "UC", 1, 0)

  roc_object <- roc(outcome, probability, levels = c(0, 1), direction = "<")
  auc_value <- as.numeric(auc(roc_object))
  set.seed(20261212)
  bootstrap_auc <- replicate(2000, {
    cases <- which(outcome == 1)
    controls <- which(outcome == 0)
    sampled <- c(
      sample(cases, length(cases), replace = TRUE),
      sample(controls, length(controls), replace = TRUE)
    )
    as.numeric(auc(roc(
      outcome[sampled],
      probability[sampled],
      levels = c(0, 1),
      direction = "<",
      quiet = TRUE
    )))
  })
  calibration <- glm(outcome ~ linear_predictor, family = binomial())
  calibration_intercept <- unname(coef(summary(calibration))[1L, 1L])
  calibration_slope <- unname(coef(summary(calibration))[2L, 1L])
  brier <- mean((probability - outcome)^2)
  prevalence <- mean(outcome)
  brier_baseline <- mean((prevalence - outcome)^2)

  metric_rows[[accession]] <- data.frame(
    accession = accession,
    n = length(outcome),
    cases = sum(outcome == 1),
    controls = sum(outcome == 0),
    prevalence = prevalence,
    auc = auc_value,
    auc_ci_lower = quantile(bootstrap_auc, 0.025, na.rm = TRUE),
    auc_ci_upper = quantile(bootstrap_auc, 0.975, na.rm = TRUE),
    brier = brier,
    brier_prevalence_baseline = brier_baseline,
    calibration_intercept = calibration_intercept,
    calibration_slope = calibration_slope,
    lambda = cv_fit$lambda.min,
    stringsAsFactors = FALSE
  )
  prediction_rows[[accession]] <- data.frame(
    accession = accession,
    gsm = meta$gsm,
    diagnosis = meta$diagnosis,
    outcome = outcome,
    MTHFD2_z = matrix["MTHFD2", ],
    ME2_z = matrix["ME2", ],
    linear_predictor = linear_predictor,
    probability = probability,
    stringsAsFactors = FALSE
  )
}

write.table(
  data.frame(term = names(coefficients), coefficient = coefficients),
  file = file.path(outdir, "fixed_model_coefficients.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
metrics <- do.call(rbind, metric_rows)
write.table(
  metrics,
  file = file.path(outdir, "external_validation_metrics.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
predictions <- do.call(rbind, prediction_rows)
write.table(
  predictions,
  file = file.path(outdir, "external_predictions.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

print(data.frame(term = names(coefficients), coefficient = coefficients))
print(metrics)
cat("Wrote model results to:", normalizePath(outdir), "\n")
