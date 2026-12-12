#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) {
  stop(
    "Usage: run_discovery_meta.R ",
    "<processed-dir> <selection-file> <outdir>"
  )
}

processed_dir <- normalizePath(args[[1L]], mustWork = TRUE)
selection_file <- normalizePath(args[[2L]], mustWork = TRUE)
outdir <- args[[3L]]
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

suppressPackageStartupMessages({
  library(limma)
  library(metafor)
})

selection <- read.delim(
  selection_file,
  check.names = FALSE,
  fileEncoding = "UTF-8-BOM"
)
selection <- selection[toupper(selection$included) == "TRUE", , drop = FALSE]

cohorts <- c("GSE75214", "GSE87466", "GSE38713")
cohort_results <- list()

read_gene_matrix <- function(accession) {
  path <- file.path(processed_dir, paste0(accession, "_gene_expression.tsv.gz"))
  x <- read.delim(
    gzfile(path),
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  genes <- x[[1L]]
  mat <- as.matrix(x[, -1L, drop = FALSE])
  storage.mode(mat) <- "double"
  rownames(mat) <- genes
  mat
}

for (accession in cohorts) {
  expression <- read_gene_matrix(accession)
  meta <- selection[
    selection$accession == accession &
      selection$analysis_role == "discovery",
    ,
    drop = FALSE
  ]
  stopifnot(all(meta$gsm %in% colnames(expression)))
  expression <- expression[, meta$gsm, drop = FALSE]

  group <- factor(meta$diagnosis, levels = c("Control", "UC"))
  if (anyNA(group)) {
    stop(accession, ": unknown diagnosis in discovery samples")
  }
  design <- model.matrix(~0 + group)
  colnames(design) <- levels(group)
  fit <- lmFit(expression, design)
  contrast <- makeContrasts(UC - Control, levels = design)
  fit <- eBayes(contrasts.fit(fit, contrast))
  table <- topTable(fit, coef = 1L, number = Inf, sort.by = "P")

  table <- data.frame(
    gene = rownames(table),
    logFC = table$logFC,
    t = table$t,
    p_value = table$P.Value,
    fdr = table$adj.P.Val,
    AveExpr = table$AveExpr,
    accession = accession,
    stringsAsFactors = FALSE
  )
  table$se <- abs(table$logFC / table$t)
  table$se[!is.finite(table$se) | table$se <= 0] <- NA_real_
  table <- table[order(table$fdr, table$p_value, -abs(table$logFC)), ]

  output <- file.path(outdir, paste0(accession, "_limma.tsv"))
  write.table(
    table,
    file = output,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )
  cohort_results[[accession]] <- table
}

common_genes <- Reduce(intersect, lapply(cohort_results, function(x) x$gene))
effect_matrix <- data.frame(gene = common_genes, stringsAsFactors = FALSE)
for (accession in cohorts) {
  value <- cohort_results[[accession]][
    match(common_genes, cohort_results[[accession]]$gene),
    c("logFC", "se", "p_value", "fdr")
  ]
  names(value) <- paste(accession, names(value), sep = "_")
  effect_matrix <- cbind(effect_matrix, value)
}

meta_rows <- vector("list", length(common_genes))
for (i in seq_along(common_genes)) {
  effects <- unlist(effect_matrix[i, paste0(cohorts, "_logFC")], use.names = FALSE)
  errors <- unlist(effect_matrix[i, paste0(cohorts, "_se")], use.names = FALSE)
  keep <- is.finite(effects) & is.finite(errors) & errors > 0
  if (sum(keep) < 2L) {
    next
  }
  fit <- rma(
    yi = effects[keep],
    sei = errors[keep],
    method = "DL",
    test = "z"
  )
  meta_rows[[i]] <- data.frame(
    gene = common_genes[i],
    cohorts = sum(keep),
    meta_logFC = as.numeric(fit$beta),
    meta_se = fit$se,
    z = fit$zval,
    p_value = fit$pval,
    ci_lower = fit$ci.lb,
    ci_upper = fit$ci.ub,
    tau2 = fit$tau2,
    I2 = fit$I2,
    Q = fit$QE,
    Q_p = fit$QEp,
    stringsAsFactors = FALSE
  )
}
meta_results <- do.call(rbind, meta_rows)
meta_results$fdr <- p.adjust(meta_results$p_value, method = "BH")
meta_results$direction_consistency <- vapply(
  seq_len(nrow(meta_results)),
  function(i) {
    values <- unlist(
      effect_matrix[
        match(meta_results$gene[i], effect_matrix$gene),
        paste0(cohorts, "_logFC")
      ],
      use.names = FALSE
    )
    max(
      mean(values > 0, na.rm = TRUE),
      mean(values < 0, na.rm = TRUE)
    )
  },
  numeric(1)
)
meta_results <- meta_results[
  order(meta_results$fdr, meta_results$p_value, -abs(meta_results$meta_logFC)),
]

write.table(
  effect_matrix,
  file = file.path(outdir, "discovery_effects_wide.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
write.table(
  meta_results,
  file = file.path(outdir, "discovery_meta_analysis.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

targets <- c("MTHFD2", "ME2", "PYCR1", "CAT", "SOD2", "GPX4")
target_table <- meta_results[meta_results$gene %in% targets, ]
write.table(
  target_table,
  file = file.path(outdir, "candidate_meta_results.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

summary <- data.frame(
  metric = c(
    "meta_genes",
    "meta_fdr_0.05",
    "meta_fdr_0.05_abs_logfc_0.5"
  ),
  value = c(
    nrow(meta_results),
    sum(meta_results$fdr < 0.05, na.rm = TRUE),
    sum(meta_results$fdr < 0.05 & abs(meta_results$meta_logFC) > 0.5, na.rm = TRUE)
  )
)
write.table(
  summary,
  file = file.path(outdir, "meta_summary.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

print(summary)
print(target_table)
cat("Wrote discovery results to:", normalizePath(outdir), "\n")
