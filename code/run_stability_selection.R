#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
if (!length(args) %in% c(4L, 5L)) {
  stop(
    "Usage: run_stability_selection.R ",
    "<processed-dir> <selection-file> <candidate-file> <outdir> [feature-limit]"
  )
}

processed_dir <- normalizePath(args[[1L]], mustWork = TRUE)
selection_file <- normalizePath(args[[2L]], mustWork = TRUE)
candidate_file <- normalizePath(args[[3L]], mustWork = TRUE)
outdir <- args[[4L]]
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

iterations <- 1000L
cores <- max(1L, min(4L, parallel::detectCores(logical = FALSE)))
top_n <- 50L
feature_limit <- if (length(args) == 5L) as.integer(args[[5L]]) else 20L
keep_rf <- feature_limit
keep_svm <- feature_limit

suppressPackageStartupMessages({
  library(glmnet)
  library(ranger)
  library(e1071)
})

selection <- read.delim(
  selection_file,
  check.names = FALSE,
  fileEncoding = "UTF-8-BOM"
)
selection <- selection[toupper(selection$included) == "TRUE", , drop = FALSE]
candidates <- read.delim(candidate_file, check.names = FALSE)
candidates <- candidates[
  candidates$detected_in_meta == TRUE,
  ,
  drop = FALSE
]
candidates <- candidates[order(candidates$p_value), , drop = FALSE]
genes <- head(candidates$gene, top_n)

cohorts <- c("GSE75214", "GSE87466", "GSE38713")
parts <- list()
metadata <- list()
for (accession in cohorts) {
  path <- file.path(processed_dir, paste0(accession, "_gene_expression.tsv.gz"))
  data <- read.delim(gzfile(path), check.names = FALSE)
  matrix <- as.matrix(data[match(genes, data[[1L]]), -1L, drop = FALSE])
  storage.mode(matrix) <- "double"
  rownames(matrix) <- genes
  colnames(matrix) <- names(data)[-1L]
  meta <- selection[
    selection$accession == accession &
      selection$analysis_role == "discovery",
    ,
    drop = FALSE
  ]
  matrix <- matrix[, meta$gsm, drop = FALSE]
  matrix <- t(scale(t(matrix), center = TRUE, scale = TRUE))
  parts[[accession]] <- matrix
  metadata[[accession]] <- data.frame(
    accession = accession,
    gsm = meta$gsm,
    diagnosis = meta$diagnosis,
    cohort = accession,
    stringsAsFactors = FALSE
  )
}

x <- t(do.call(cbind, parts))
meta <- do.call(rbind, metadata)
meta <- meta[match(rownames(x), meta$gsm), , drop = FALSE]
y <- ifelse(meta$diagnosis == "UC", 1L, 0L)
strata <- paste(meta$cohort, y, sep = "_")
stratum_index <- split(seq_along(y), strata)

set.seed(20261212)
bootstrap_indices <- lapply(seq_len(iterations), function(i) {
  unlist(lapply(stratum_index, function(index) {
    sample(index, length(index), replace = TRUE)
  }))
})

full_cv <- cv.glmnet(
  x = x,
  y = y,
  family = "binomial",
  alpha = 1,
  standardize = FALSE,
  type.measure = "deviance"
)
lasso_lambda <- full_cv$lambda.1se

run_iteration <- function(index) {
  sample_rows <- bootstrap_indices[[index]]
  xb <- x[sample_rows, , drop = FALSE]
  yb <- y[sample_rows]
  if (length(unique(yb)) < 2L) {
    return(NULL)
  }

  lasso_fit <- glmnet(
    x = xb,
    y = yb,
    family = "binomial",
    alpha = 1,
    standardize = FALSE,
    lambda = lasso_lambda
  )
  lasso_coef <- as.matrix(coef(lasso_fit))[-1L, 1L]
  lasso_selected <- names(lasso_coef)[abs(lasso_coef) > 1e-8]

  rf_fit <- ranger(
    x = xb,
    y = factor(yb),
    num.trees = 150,
    importance = "impurity",
    probability = TRUE,
    seed = 20260000 + index,
    num.threads = 1,
    verbose = FALSE
  )
  rf_importance <- rf_fit$variable.importance
  rf_selected <- names(sort(rf_importance, decreasing = TRUE))[seq_len(
    min(keep_rf, length(rf_importance))
  )]

  active <- colnames(xb)
  while (length(active) > keep_svm) {
    svm_fit <- svm(
      x = xb[, active, drop = FALSE],
      y = factor(yb),
      kernel = "linear",
      cost = 1,
      scale = FALSE
    )
    weights <- t(svm_fit$coefs) %*% svm_fit$SV
    weights <- abs(as.numeric(weights))
    names(weights) <- active
    remove_count <- max(1L, ceiling(length(active) * 0.1))
    remove <- names(sort(weights))[seq_len(min(remove_count, length(weights) - keep_svm))]
    active <- setdiff(active, remove)
  }
  svm_selected <- active

  algorithm_count <- table(c(lasso_selected, rf_selected, svm_selected))
  consensus <- names(algorithm_count[algorithm_count >= 2L])
  differences <- colMeans(xb[yb == 1, , drop = FALSE]) -
    colMeans(xb[yb == 0, , drop = FALSE])

  list(
    lasso = lasso_selected,
    rf = rf_selected,
    svm = svm_selected,
    consensus = consensus,
    direction = sign(differences[consensus])
  )
}

cluster <- parallel::makeCluster(cores)
on.exit(parallel::stopCluster(cluster), add = TRUE)
parallel::clusterExport(
  cluster,
  c(
    "bootstrap_indices", "x", "y", "lasso_lambda",
    "keep_rf", "keep_svm"
  ),
  envir = environment()
)
parallel::clusterEvalQ(cluster, {
  suppressPackageStartupMessages({
    library(glmnet)
    library(ranger)
    library(e1071)
  })
  NULL
})

results <- parallel::parLapplyLB(cluster, seq_len(iterations), run_iteration)
valid <- Filter(Negate(is.null), results)

record <- data.frame(
  gene = genes,
  consensus_count = 0L,
  direction_positive = 0L,
  direction_negative = 0L,
  lasso_count = 0L,
  random_forest_count = 0L,
  svm_rfe_count = 0L,
  stringsAsFactors = FALSE
)
rownames(record) <- record$gene

for (result in valid) {
  record[result$lasso, "lasso_count"] <-
    record[result$lasso, "lasso_count"] + 1L
  record[result$rf, "random_forest_count"] <-
    record[result$rf, "random_forest_count"] + 1L
  record[result$svm, "svm_rfe_count"] <-
    record[result$svm, "svm_rfe_count"] + 1L
  if (length(result$consensus)) {
    record[result$consensus, "consensus_count"] <-
      record[result$consensus, "consensus_count"] + 1L
    positive <- result$consensus[result$direction > 0]
    negative <- result$consensus[result$direction < 0]
    record[positive, "direction_positive"] <-
      record[positive, "direction_positive"] + 1L
    record[negative, "direction_negative"] <-
      record[negative, "direction_negative"] + 1L
  }
}

valid_n <- length(valid)
record$consensus_frequency <- record$consensus_count / valid_n
record$direction_consistency <- ifelse(
  record$consensus_count == 0,
  NA_real_,
  pmax(record$direction_positive, record$direction_negative) /
    record$consensus_count
)
record$strict_stable <- record$consensus_frequency >= 0.8 &
  record$direction_consistency >= 0.9
record <- record[
  order(-record$consensus_frequency, -record$direction_consistency),
]

write.table(
  record,
  file = file.path(outdir, "stability_selection.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
write.table(
  data.frame(
    metric = c(
      "iterations_requested",
      "iterations_valid",
      "candidate_genes",
      "lasso_lambda",
      "parallel_cores",
      "strict_stable_gene_count"
    ),
    value = c(
      iterations,
      valid_n,
      length(genes),
      lasso_lambda,
      cores,
      sum(record$strict_stable)
    )
  ),
  file = file.path(outdir, "stability_summary.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

print(head(record, 20))
cat("Wrote stability results to:", normalizePath(outdir), "\n")
