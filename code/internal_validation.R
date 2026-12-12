#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) {
  stop(
    "Usage: internal_validation.R ",
    "<processed-dir> <selection-file> <outdir>"
  )
}

processed_dir <- normalizePath(args[[1L]], mustWork = TRUE)
selection_file <- normalizePath(args[[2L]], mustWork = TRUE)
outdir <- args[[3L]]
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

suppressPackageStartupMessages(library(pROC))

selection <- read.delim(
  selection_file,
  check.names = FALSE,
  fileEncoding = "UTF-8-BOM"
)
selection <- selection[toupper(selection$included) == "TRUE", , drop = FALSE]
genes <- c("MTHFD2", "ME2")
cohorts <- c("GSE75214", "GSE87466", "GSE38713")

read_genes <- function(accession) {
  path <- file.path(processed_dir, paste0(accession, "_gene_expression.tsv.gz"))
  data <- read.delim(gzfile(path), check.names = FALSE)
  matrix <- as.matrix(data[match(genes, data[[1L]]), -1L, drop = FALSE])
  storage.mode(matrix) <- "double"
  rownames(matrix) <- genes
  colnames(matrix) <- names(data)[-1L]
  matrix
}

standardize <- function(matrix) {
  t(scale(t(matrix), center = TRUE, scale = TRUE))
}

parts <- list()
metadata <- list()
for (accession in cohorts) {
  matrix <- read_genes(accession)
  meta <- selection[
    selection$accession == accession &
      selection$analysis_role == "discovery",
    ,
    drop = FALSE
  ]
  matrix <- matrix[, meta$gsm, drop = FALSE]
  parts[[accession]] <- standardize(matrix)
  metadata[[accession]] <- data.frame(
    accession = accession,
    gsm = meta$gsm,
    diagnosis = meta$diagnosis,
    stringsAsFactors = FALSE
  )
}

x <- t(cbind(parts[[1L]], parts[[2L]], parts[[3L]]))
meta <- do.call(rbind, metadata)
meta <- meta[match(rownames(x), meta$gsm), , drop = FALSE]
y <- ifelse(meta$diagnosis == "UC", 1L, 0L)
strata <- paste(meta$accession, y, sep = "_")
stratum_index <- split(seq_along(y), strata)

fit_model <- function(index) {
  data <- data.frame(y = y[index], x[index, , drop = FALSE])
  glm(y ~ ., data = data, family = binomial())
}

auc_value <- function(model, index) {
  probability <- predict(model, newdata = data.frame(x[index, , drop = FALSE]), type = "response")
  if (length(unique(y[index])) < 2L) {
    return(NA_real_)
  }
  as.numeric(auc(
    y[index],
    probability,
    levels = c(0, 1),
    direction = "<",
    quiet = TRUE
  ))
}

full_model <- fit_model(seq_along(y))
apparent_auc <- auc_value(full_model, seq_along(y))

set.seed(20261212)
optimism <- replicate(200, {
  index <- unlist(lapply(stratum_index, function(rows) {
    sample(rows, length(rows), replace = TRUE)
  }))
  model <- fit_model(index)
  boot_auc <- auc_value(model, index)
  original_auc <- auc_value(model, seq_along(y))
  boot_auc - original_auc
})

summary <- data.frame(
  metric = c(
    "n",
    "apparent_auc",
    "mean_optimism",
    "optimism_corrected_auc",
    "optimism_corrected_ci_lower",
    "optimism_corrected_ci_upper"
  ),
  value = c(
    length(y),
    apparent_auc,
    mean(optimism, na.rm = TRUE),
    apparent_auc - mean(optimism, na.rm = TRUE),
    apparent_auc - quantile(optimism, 0.975, na.rm = TRUE),
    apparent_auc - quantile(optimism, 0.025, na.rm = TRUE)
  )
)
write.table(
  summary,
  file = file.path(outdir, "bootstrap_optimism.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

lolo_rows <- list()
for (test_cohort in cohorts) {
  train_cohorts <- setdiff(cohorts, test_cohort)
  train_index <- which(meta$accession %in% train_cohorts)
  test_index <- which(meta$accession == test_cohort)
  model <- fit_model(train_index)
  lolo_rows[[test_cohort]] <- data.frame(
    test_cohort = test_cohort,
    train_cohorts = paste(train_cohorts, collapse = ","),
    n_test = length(test_index),
    auc = auc_value(model, test_index)
  )
}
lolo <- do.call(rbind, lolo_rows)
write.table(
  lolo,
  file = file.path(outdir, "leave_one_cohort_out.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

print(summary)
print(lolo)
cat("Wrote internal validation results to:", normalizePath(outdir), "\n")
