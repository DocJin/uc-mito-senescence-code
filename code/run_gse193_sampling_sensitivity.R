#!/usr/bin/env Rscript

dir.create("outputs/gse193677_sampling", recursive = TRUE, showWarnings = FALSE)

rank_auc <- function(outcome, score) {
  positive <- outcome == 1
  n_positive <- sum(positive)
  n_negative <- sum(!positive)
  ranks <- rank(score, ties.method = "average")
  (sum(ranks[positive]) - n_positive * (n_positive + 1) / 2) /
    (n_positive * n_negative)
}

model_score <- function(data) {
  mthfd2_z <- as.numeric(scale(data$MTHFD2_log2_cpm))
  me2_z <- as.numeric(scale(data$ME2_log2_cpm))
  1.3172027 * mthfd2_z - 0.9873072 * me2_z
}

expression <- read.delim(
  "outputs/gse193677/GSE193677_sample_target_expression.tsv",
  check.names = FALSE,
  fileEncoding = "UTF-8-BOM"
)
inventory <- read.delim(
  "outputs/geo_inventory/geo_sample_inventory_GSE193677.tsv",
  check.names = FALSE,
  fileEncoding = "UTF-8-BOM"
)

inventory_small <- inventory[
  inventory$diagnosis %in% c("UC", "Control") &
    inventory$tissue != "Ileum",
  c("title", "patient_id", "diagnosis", "tissue")
]
inventory_small$sample_title <- sub(",.*$", "", inventory_small$title)
expression_small <- expression[
  ,
  setdiff(
    names(expression),
    c("patient_id", "diagnosis", "tissue")
  ),
  drop = FALSE
]
data <- merge(
  expression_small,
  inventory_small,
  by = "sample_title",
  all = FALSE
)
data$axis <- data$MTHFD2_log2_cpm - data$ME2_log2_cpm
data$outcome <- ifelse(data$diagnosis == "UC", 1L, 0L)

current <- data[data$included %in% c("True", "TRUE", TRUE), , drop = FALSE]
current_auc <- rank_auc(current$outcome, model_score(current))

patient <- aggregate(
  cbind(MTHFD2_log2_cpm, ME2_log2_cpm, axis) ~ patient_id + diagnosis,
  data = data,
  FUN = mean
)
patient$outcome <- ifelse(patient$diagnosis == "UC", 1L, 0L)
patient_auc <- rank_auc(patient$outcome, model_score(patient))

set.seed(20261212)
groups <- split(seq_len(nrow(data)), data$patient_id)
patient_label <- data$patient_id[match(names(groups), data$patient_id)]
random_auc <- numeric(1000)
for (iteration in seq_len(1000)) {
  index <- vapply(groups, function(group) sample(group, 1L), integer(1))
  sample_data <- data[index, , drop = FALSE]
  random_auc[iteration] <- rank_auc(
    sample_data$outcome,
    model_score(sample_data)
  )
}
random_table <- data.frame(
  iteration = seq_along(random_auc),
  auc = random_auc
)
write.table(
  random_table,
  "outputs/gse193677_sampling/random_biopsy_auc.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

multi_sample <- data[
  data$patient_id %in% names(groups)[lengths(groups) > 1],
]
variability <- aggregate(
  axis ~ patient_id + diagnosis,
  data = multi_sample,
  FUN = function(value) {
    c(
      n = length(value),
      sd = sd(value),
      range = diff(range(value))
    )
  }
)
variability <- data.frame(
  patient_id = variability$patient_id,
  diagnosis = variability$diagnosis,
  n_biopsies = variability$axis[, "n"],
  axis_sd = variability$axis[, "sd"],
  axis_range = variability$axis[, "range"]
)
write.table(
  variability,
  "outputs/gse193677_sampling/within_patient_axis_variability.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

summary_table <- data.frame(
  analysis = c(
    "Primary one-biopsy-per-participant",
    "Mean of all colon biopsies per participant",
    "Random one biopsy, median",
    "Random one biopsy, 2.5th percentile",
    "Random one biopsy, 97.5th percentile"
  ),
  n_participants = c(
    nrow(current),
    nrow(patient),
    nrow(patient),
    nrow(patient),
    nrow(patient)
  ),
  samples = c(
    nrow(current),
    nrow(data),
    nrow(patient),
    nrow(patient),
    nrow(patient)
  ),
  auc = c(
    current_auc,
    patient_auc,
    median(random_auc),
    quantile(random_auc, 0.025),
    quantile(random_auc, 0.975)
  )
)
write.table(
  summary_table,
  "outputs/gse193677_sampling/sampling_sensitivity_summary.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

cat("Data samples:", nrow(data), "participants:", nrow(patient), "\n")
print(summary_table)
cat("Within-patient variability summary:\n")
print(summary(variability$axis_sd))
print(summary(variability$axis_range))
