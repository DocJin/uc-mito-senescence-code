#!/usr/bin/env Rscript

dir.create("outputs/clinical_covariates", recursive = TRUE, showWarnings = FALSE)

extract_lm <- function(fit, term) {
  coefficient_table <- summary(fit)$coefficients
  if (!term %in% rownames(coefficient_table)) {
    return(c(estimate = NA, std_error = NA, p = NA))
  }
  confidence <- confint(fit)
  c(
    estimate = coefficient_table[term, "Estimate"],
    std_error = coefficient_table[term, "Std. Error"],
    ci_lower = confidence[term, 1],
    ci_upper = confidence[term, 2],
    p = coefficient_table[term, "Pr(>|t|)"]
  )
}

## GSE38713: diagnosis effect before and after age/sex adjustment
covariates_38713 <- read.delim(
  "outputs/clinical_covariates/GSE38713_clinical_covariates.tsv",
  check.names = FALSE,
  fileEncoding = "UTF-8-BOM"
)
expression_38713 <- read.delim(
  gzfile("data/processed/GSE38713_gene_expression.tsv.gz"),
  check.names = FALSE
)
matrix_38713 <- as.matrix(
  expression_38713[
    match(c("MTHFD2", "ME2"), expression_38713[[1L]]),
    -1L,
    drop = FALSE
  ]
)
storage.mode(matrix_38713) <- "double"
rownames(matrix_38713) <- c("MTHFD2", "ME2")
colnames(matrix_38713) <- names(expression_38713)[-1L]
matrix_38713 <- matrix_38713[, covariates_38713$gsm, drop = FALSE]
matrix_38713 <- t(scale(t(matrix_38713)))

covariates_38713$MTHFD2 <- matrix_38713["MTHFD2", covariates_38713$gsm]
covariates_38713$ME2 <- matrix_38713["ME2", covariates_38713$gsm]
covariates_38713$axis <- covariates_38713$MTHFD2 - covariates_38713$ME2
covariates_38713$age <- as.numeric(covariates_38713[["age (years)"]])
covariates_38713$sex <- factor(
  tolower(covariates_38713$gender),
  levels = c("female", "male")
)
covariates_38713$diagnosis <- factor(
  covariates_38713$diagnosis,
  levels = c("Control", "UC")
)
write.table(
  covariates_38713,
  "outputs/clinical_covariates/GSE38713_clinical_values.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

adjustment_rows <- list()
for (metric in c("MTHFD2", "ME2", "axis")) {
  formula_unadjusted <- as.formula(paste(metric, "~ diagnosis"))
  formula_adjusted <- as.formula(paste(metric, "~ diagnosis + age + sex"))
  unadjusted <- lm(formula_unadjusted, data = covariates_38713)
  adjusted <- lm(formula_adjusted, data = covariates_38713)
  unadjusted_effect <- extract_lm(unadjusted, "diagnosisUC")
  adjusted_effect <- extract_lm(adjusted, "diagnosisUC")
  adjustment_rows[[length(adjustment_rows) + 1L]] <- data.frame(
    metric = metric,
    n = nrow(covariates_38713),
    unadjusted_estimate = unadjusted_effect[["estimate"]],
    unadjusted_p = unadjusted_effect[["p"]],
    adjusted_estimate = adjusted_effect[["estimate"]],
    adjusted_ci_lower = adjusted_effect[["ci_lower"]],
    adjusted_ci_upper = adjusted_effect[["ci_upper"]],
    adjusted_p = adjusted_effect[["p"]],
    attenuation_fraction = 1 -
      adjusted_effect[["estimate"]] / unadjusted_effect[["estimate"]]
  )
}
covariate_adjustment <- do.call(rbind, adjustment_rows)
covariate_adjustment$unadjusted_bh <- p.adjust(
  covariate_adjustment$unadjusted_p,
  method = "BH"
)
covariate_adjustment$adjusted_bh <- p.adjust(
  covariate_adjustment$adjusted_p,
  method = "BH"
)
write.table(
  covariate_adjustment,
  "outputs/clinical_covariates/GSE38713_age_sex_adjustment.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

## GSE193677: within-UC associations with clinical activity
covariates_193 <- read.delim(
  "outputs/clinical_covariates/GSE193677_clinical_covariates.tsv",
  check.names = FALSE,
  fileEncoding = "UTF-8-BOM"
)
expression_193 <- read.delim(
  "outputs/gse193677/GSE193677_sample_target_expression.tsv",
  check.names = FALSE,
  fileEncoding = "UTF-8-BOM"
)
predictions_193 <- read.delim(
  "outputs/gse193677/GSE193677_external_predictions.tsv",
  check.names = FALSE,
  fileEncoding = "UTF-8-BOM"
)

uc <- covariates_193[covariates_193$diagnosis == "UC", ]
uc <- merge(
  uc,
  expression_193[
    expression_193$included %in% c(TRUE, "TRUE", "True"),
    c("gsm", "MTHFD2_log2_cpm", "ME2_log2_cpm")
  ],
  by = "gsm",
  all.x = FALSE
)
uc <- merge(
  uc,
  predictions_193[, c("gsm", "probability")],
  by = "gsm",
  all.x = FALSE
)
uc$axis <- uc$MTHFD2_log2_cpm - uc$ME2_log2_cpm
uc$model_probability <- uc$probability
uc$age <- suppressWarnings(as.numeric(uc$study_eligibility_age_at_endo))
uc$sex <- factor(uc$demographics_gender, levels = c("Female", "Male"))
write.table(
  uc,
  "outputs/clinical_covariates/GSE193677_uc_clinical_values.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

continuous_fields <- c(
  "ibdmesuc_mayo_score",
  "crp_jjmgl_log2",
  "log2_fecalcalpro_mgperg",
  "ibd_endoseverity_4levels"
)
ordinal_endoscopy <- c(
  "Inactive" = 0,
  "Mild" = 1,
  "Moderate" = 2,
  "Severe" = 3
)

association_rows <- list()
for (metric in c("MTHFD2_log2_cpm", "ME2_log2_cpm", "axis", "model_probability")) {
  for (field in continuous_fields) {
    value <- uc[[field]]
    if (field == "ibd_endoseverity_4levels") {
      value <- unname(ordinal_endoscopy[value])
    } else {
      value <- suppressWarnings(as.numeric(value))
    }
    complete <- is.finite(value) & is.finite(uc[[metric]])
    if (sum(complete) < 10) {
      next
    }
    correlation <- cor.test(
      value[complete],
      uc[[metric]][complete],
      method = "spearman",
      exact = FALSE
    )
    adjusted_data <- uc[complete, , drop = FALSE]
    adjusted_data$clinical_value <- value[complete]
    adjusted_fit <- lm(
      as.formula(paste(metric, "~ clinical_value + age + sex")),
      data = adjusted_data
    )
    adjusted_effect <- extract_lm(adjusted_fit, "clinical_value")
    association_rows[[length(association_rows) + 1L]] <- data.frame(
      metric = metric,
      clinical_measure = field,
      n = sum(complete),
      spearman_rho = unname(correlation$estimate),
      spearman_p = correlation$p.value,
      adjusted_estimate = adjusted_effect[["estimate"]],
      adjusted_p = adjusted_effect[["p"]]
    )
  }
}
associations <- do.call(rbind, association_rows)
associations$spearman_bh <- p.adjust(associations$spearman_p, method = "BH")
associations$adjusted_bh <- p.adjust(associations$adjusted_p, method = "BH")
write.table(
  associations,
  "outputs/clinical_covariates/GSE193677_activity_associations.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

clinician_data <- uc[
  uc$ibd_clinicianmeasure_inactive_active %in% c("Inactive", "Active"),
]
clinician_data$clinician_status <- factor(
  clinician_data$ibd_clinicianmeasure_inactive_active,
  levels = c("Inactive", "Active")
)
clinician_rows <- list()
for (metric in c("MTHFD2_log2_cpm", "ME2_log2_cpm", "axis", "model_probability")) {
  test <- wilcox.test(
    x = clinician_data[[metric]][
      clinician_data$clinician_status == "Active"
    ],
    y = clinician_data[[metric]][
      clinician_data$clinician_status == "Inactive"
    ],
    exact = FALSE
  )
  clinician_rows[[length(clinician_rows) + 1L]] <- data.frame(
    metric = metric,
    inactive_n = sum(clinician_data$clinician_status == "Inactive"),
    active_n = sum(clinician_data$clinician_status == "Active"),
    inactive_median = median(
      clinician_data[[metric]][clinician_data$clinician_status == "Inactive"]
    ),
    active_median = median(
      clinician_data[[metric]][clinician_data$clinician_status == "Active"]
    ),
    wilcoxon_p = test$p.value
  )
}
clinician <- do.call(rbind, clinician_rows)
clinician$bh_fdr <- p.adjust(clinician$wilcoxon_p, method = "BH")
write.table(
  clinician,
  "outputs/clinical_covariates/GSE193677_clinician_activity_tests.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

cat("GSE38713 age/sex adjustment:\n")
print(covariate_adjustment)
cat("GSE193677 within-UC associations:\n")
print(associations)
cat("GSE193677 clinician activity tests:\n")
print(clinician)
