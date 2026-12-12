#!/usr/bin/env Rscript

dir.create("outputs/coherence", recursive = TRUE, showWarnings = FALSE)

correlation_row <- function(x, y, dataset, group, n_label = "") {
  complete <- is.finite(x) & is.finite(y)
  test <- cor.test(
    x[complete],
    y[complete],
    method = "spearman",
    exact = FALSE
  )
  data.frame(
    dataset = dataset,
    group = group,
    n = sum(complete),
    n_label = n_label,
    spearman_rho = unname(test$estimate),
    p_value = test$p.value
  )
}

rows <- list()

selection <- read.delim(
  "outputs/sample_selection/sample_selection_included.tsv",
  check.names = FALSE,
  fileEncoding = "UTF-8-BOM"
)
selection <- selection[toupper(selection$included) == "TRUE", ]
for (accession in c("GSE75214", "GSE87466", "GSE38713")) {
  expression <- read.delim(
    gzfile(file.path(
      "data/processed",
      paste0(accession, "_gene_expression.tsv.gz")
    )),
    check.names = FALSE
  )
  matrix <- as.matrix(
    expression[match(c("MTHFD2", "ME2"), expression[[1L]]), -1L]
  )
  storage.mode(matrix) <- "double"
  rownames(matrix) <- c("MTHFD2", "ME2")
  colnames(matrix) <- names(expression)[-1L]
  meta <- selection[
    selection$accession == accession &
      selection$analysis_role == "discovery",
  ]
  gsm <- meta$gsm
  diagnosis <- meta$diagnosis
  rows[[length(rows) + 1L]] <- correlation_row(
    matrix["MTHFD2", gsm],
    matrix["ME2", gsm],
    accession,
    "All discovery samples"
  )
  for (group in c("Control", "UC")) {
    selected <- gsm[diagnosis == group]
    rows[[length(rows) + 1L]] <- correlation_row(
      matrix["MTHFD2", selected],
      matrix["ME2", selected],
      accession,
      group
    )
  }
}

immune <- read.delim(
  "outputs/single_cell/GSE125527_patient_celltype_pseudobulk.tsv",
  check.names = FALSE
)
for (cell_type in sort(unique(immune$cell_type))) {
  data <- immune[immune$cell_type == cell_type, ]
  rows[[length(rows) + 1L]] <- correlation_row(
    data$MTHFD2_log1p_cp10k,
    data$ME2_log1p_cp10k,
    "GSE125527",
    "All rectal donors",
    cell_type
  )
  for (group in c("healthy", "diseased")) {
    subset <- data[data$disease == group, ]
    rows[[length(rows) + 1L]] <- correlation_row(
      subset$MTHFD2_log1p_cp10k,
      subset$ME2_log1p_cp10k,
      "GSE125527",
      group,
      cell_type
    )
  }
}

epithelial <- read.delim(
  "outputs/single_cell/GSE116222_sample_pseudobulk.tsv",
  check.names = FALSE
)
rows[[length(rows) + 1L]] <- correlation_row(
  epithelial$MTHFD2_log1p_cp10k,
  epithelial$ME2_log1p_cp10k,
  "GSE116222",
  "All epithelial libraries"
)

bulk193 <- read.delim(
  "outputs/gse193677/GSE193677_sample_target_expression.tsv",
  check.names = FALSE,
  fileEncoding = "UTF-8-BOM"
)
bulk193 <- bulk193[bulk193$included %in% c("True", "TRUE", TRUE), ]
bulk193 <- bulk193[bulk193$diagnosis %in% c("UC", "Control"), ]
rows[[length(rows) + 1L]] <- correlation_row(
  bulk193$MTHFD2_log2_cpm,
  bulk193$ME2_log2_cpm,
  "GSE193677",
  "All participants"
)
for (group in c("Control", "UC")) {
  data <- bulk193[bulk193$diagnosis == group, ]
  rows[[length(rows) + 1L]] <- correlation_row(
    data$MTHFD2_log2_cpm,
    data$ME2_log2_cpm,
    "GSE193677",
    group
  )
}

results <- do.call(rbind, rows)
results$bh_fdr <- p.adjust(results$p_value, method = "BH")
write.table(
  results,
  "outputs/coherence/MTHFD2_ME2_spearman.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
print(results)
