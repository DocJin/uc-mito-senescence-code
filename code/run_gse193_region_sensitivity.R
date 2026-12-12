#!/usr/bin/env Rscript

dir.create("outputs/gse193677_region", recursive = TRUE, showWarnings = FALSE)

rank_auc <- function(outcome, score) {
  positive <- outcome == 1
  n_positive <- sum(positive)
  n_negative <- sum(!positive)
  if (n_positive < 2 || n_negative < 2) {
    return(NA_real_)
  }
  ranks <- rank(score, ties.method = "average")
  (sum(ranks[positive]) - n_positive * (n_positive + 1) / 2) /
    (n_positive * n_negative)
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
inventory$sample_title <- sub(",.*$", "", inventory$title)
inventory_small <- inventory[
  inventory$diagnosis %in% c("UC", "Control") &
    inventory$tissue != "Ileum",
  c("sample_title", "patient_id", "diagnosis", "tissue")
]
expression_small <- expression[
  ,
  setdiff(
    names(expression),
    c("patient_id", "diagnosis", "tissue")
  ),
  drop = FALSE
]
data <- merge(expression_small, inventory_small, by = "sample_title")

patient_region <- aggregate(
  cbind(MTHFD2_log2_cpm, ME2_log2_cpm) ~ patient_id + diagnosis + tissue,
  data = data,
  FUN = mean
)
patient_region$biopsies <- aggregate(
  rep(1, nrow(data)),
  by = list(
    patient_id = data$patient_id,
    diagnosis = data$diagnosis,
    tissue = data$tissue
  ),
  FUN = sum
)$x
patient_region$MTHFD2_z <- as.numeric(scale(patient_region$MTHFD2_log2_cpm))
patient_region$ME2_z <- as.numeric(scale(patient_region$ME2_log2_cpm))
patient_region$model_score <- 1.3172027 * patient_region$MTHFD2_z -
  0.9873072 * patient_region$ME2_z
patient_region$axis <- patient_region$MTHFD2_z - patient_region$ME2_z
patient_region$outcome <- ifelse(patient_region$diagnosis == "UC", 1L, 0L)
write.table(
  patient_region,
  "outputs/gse193677_region/patient_region_values.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

region_rows <- list()
for (region in sort(unique(patient_region$tissue))) {
  subset <- patient_region[patient_region$tissue == region, ]
  region_rows[[length(region_rows) + 1L]] <- data.frame(
    region = region,
    participants = nrow(subset),
    uc = sum(subset$diagnosis == "UC"),
    control = sum(subset$diagnosis == "Control"),
    mean_axis_uc = mean(subset$axis[subset$diagnosis == "UC"]),
    mean_axis_control = mean(subset$axis[subset$diagnosis == "Control"]),
    axis_difference = mean(subset$axis[subset$diagnosis == "UC"]) -
      mean(subset$axis[subset$diagnosis == "Control"]),
    auc = rank_auc(subset$outcome, subset$model_score)
  )
}
regions <- do.call(rbind, region_rows)
write.table(
  regions,
  "outputs/gse193677_region/region_sensitivity.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

selected <- data[data$included %in% c("True", "TRUE", TRUE), ]
selected_counts <- as.data.frame(table(selected$diagnosis, selected$tissue))
names(selected_counts) <- c("diagnosis", "region", "selected_samples")
write.table(
  selected_counts,
  "outputs/gse193677_region/primary_selected_region_counts.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

print(regions)
