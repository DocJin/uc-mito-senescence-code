#!/usr/bin/env Rscript

dir.create("outputs/gse193677_mixed", recursive = TRUE, showWarnings = FALSE)
suppressPackageStartupMessages(library(nlme))

data <- read.delim(
  "outputs/gse193677_region/patient_region_values.tsv",
  check.names = FALSE,
  fileEncoding = "UTF-8-BOM"
)
clinical <- read.delim(
  "outputs/clinical_covariates/GSE193677_clinical_covariates.tsv",
  check.names = FALSE,
  fileEncoding = "UTF-8-BOM"
)
clinical <- clinical[
  !duplicated(clinical$patient_id),
  c(
    "patient_id",
    "study_eligibility_age_at_endo",
    "demographics_gender"
  )
]
names(clinical) <- c("patient_id", "age", "sex")
clinical$age <- suppressWarnings(as.numeric(clinical$age))

data <- merge(data, clinical, by = "patient_id", all.x = TRUE)
data$diagnosis <- factor(data$diagnosis, levels = c("Control", "UC"))
data$tissue <- factor(data$tissue)
data$sex <- factor(data$sex, levels = c("Female", "Male"))
data$patient_id <- factor(data$patient_id)

extract_model <- function(fit, metric, model_name, weighted) {
  coefficient_table <- summary(fit)$tTable
  term <- "diagnosisUC"
  coefficient_ci <- intervals(fit, which = "fixed")$fixed[
    term,
    c("lower", "upper")
  ]
  variance <- as.numeric(VarCorr(fit)[, "Variance"])
  data.frame(
    metric = metric,
    model = model_name,
    weighted = weighted,
    rows = nrow(fit$data),
    participants = length(unique(fit$data$patient_id)),
    estimate = coefficient_table[term, "Value"],
    std_error = coefficient_table[term, "Std.Error"],
    ci_lower = coefficient_ci[["lower"]],
    ci_upper = coefficient_ci[["upper"]],
    p_value = coefficient_table[term, "p-value"],
    patient_variance = variance[1],
    residual_variance = variance[2],
    icc = variance[1] / sum(variance)
  )
}

rows <- list()
for (metric in c("MTHFD2_log2_cpm", "ME2_log2_cpm", "axis", "model_score")) {
  base_formula <- as.formula(
    paste(metric, "~ diagnosis")
  )
  region_formula <- as.formula(
    paste(metric, "~ diagnosis + tissue")
  )
  adjusted_formula <- as.formula(
    paste(metric, "~ diagnosis + tissue + age + sex")
  )

  base_fit <- lme(
    base_formula,
    random = ~1 | patient_id,
    data = data,
    method = "REML"
  )
  region_fit <- lme(
    region_formula,
    random = ~1 | patient_id,
    data = data,
    method = "REML"
  )
  adjusted_fit <- lme(
    adjusted_formula,
    random = ~1 | patient_id,
    data = data,
    method = "REML"
  )
  weighted_fit <- lme(
    adjusted_formula,
    random = ~1 | patient_id,
    weights = varFixed(~ I(1 / biopsies)),
    data = data,
    method = "REML"
  )

  rows[[length(rows) + 1L]] <- extract_model(
    base_fit,
    metric,
    "Patient random intercept",
    FALSE
  )
  rows[[length(rows) + 1L]] <- extract_model(
    region_fit,
    metric,
    "Patient random intercept + region",
    FALSE
  )
  rows[[length(rows) + 1L]] <- extract_model(
    adjusted_fit,
    metric,
    "Patient random intercept + region + age + sex",
    FALSE
  )
  rows[[length(rows) + 1L]] <- extract_model(
    weighted_fit,
    metric,
    "Patient random intercept + covariates + biopsy-count weights",
    TRUE
  )
}

results <- do.call(rbind, rows)
results$bh_fdr <- ave(
  results$p_value,
  results$model,
  FUN = function(value) p.adjust(value, method = "BH")
)
write.table(
  results,
  "outputs/gse193677_mixed/mixed_model_results.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
print(results)
