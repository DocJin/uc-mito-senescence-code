#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4L) {
  stop(
    "Usage: preprocess_gene_matrices.R ",
    "<matrix-dir> <platform-dir> <selection-file> <outdir>"
  )
}

matrix_dir <- normalizePath(args[[1L]], mustWork = TRUE)
platform_dir <- normalizePath(args[[2L]], mustWork = TRUE)
selection_file <- normalizePath(args[[3L]], mustWork = TRUE)
outdir <- args[[4L]]
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(outdir, "mapping"), recursive = TRUE, showWarnings = FALSE)

suppressPackageStartupMessages(library(limma))

selection <- read.delim(
  selection_file,
  check.names = FALSE,
  fileEncoding = "UTF-8-BOM"
)
selection <- selection[toupper(selection$included) == "TRUE", , drop = FALSE]

accession_platform <- c(
  GSE75214 = "GPL6244",
  GSE87466 = "GPL13158",
  GSE38713 = "GPL570",
  GSE179285 = "GPL6480",
  GSE16879 = "GPL570"
)

read_soft_table <- function(path, begin_marker, end_marker) {
  con <- gzfile(path, "rt")
  on.exit(close(con))
  lines <- readLines(con, warn = FALSE)
  begin <- grep(paste0("^", begin_marker), lines)
  end <- grep(paste0("^", end_marker), lines)
  if (length(begin) != 1L || length(end) != 1L) {
    stop("Could not locate table markers in ", path)
  }
  read.delim(
    text = lines[(begin + 1L):(end - 1L)],
    header = TRUE,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
}

read_series <- function(path) {
  con <- gzfile(path, "rt")
  on.exit(close(con))
  lines <- readLines(con, warn = FALSE)
  begin <- grep("^!series_matrix_table_begin", lines)
  end <- grep("^!series_matrix_table_end", lines)
  gsm_line <- grep("^!Sample_geo_accession", lines, value = TRUE)
  if (length(begin) != 1L || length(end) != 1L || length(gsm_line) != 1L) {
    stop("Invalid series matrix: ", path)
  }
  gsm_fields <- scan(
    text = gsm_line,
    what = character(),
    sep = "\t",
    quote = "\"",
    quiet = TRUE
  )
  gsm <- gsub("^\"|\"$", "", gsm_fields[-1L])
  table <- read.delim(
    text = lines[(begin + 1L):(end - 1L)],
    header = TRUE,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  values <- as.matrix(table[, -1L, drop = FALSE])
  storage.mode(values) <- "double"
  rownames(values) <- table[[1L]]
  colnames(values) <- gsm
  values
}

read_annotation <- function(platform) {
  path <- file.path(platform_dir, paste0(platform, ".annot.gz"))
  if (!file.exists(path)) {
    stop("Missing platform annotation: ", path)
  }
  annot <- read_soft_table(
    path,
    "!platform_table_begin",
    "!platform_table_end"
  )
  if (!all(c("ID", "Gene symbol") %in% names(annot))) {
    stop(platform, ": missing ID or Gene symbol columns")
  }
  annot[, c("ID", "Gene symbol"), drop = FALSE]
}

normalization_audit <- list()
mapping_audit <- list()

for (accession in names(accession_platform)) {
  platform <- accession_platform[[accession]]
  matrix_path <- file.path(
    matrix_dir,
    paste0(accession, "_series_matrix.txt.gz")
  )
  expression <- read_series(matrix_path)
  selected_gsm <- selection$gsm[selection$accession == accession]
  if (length(selected_gsm) == 0L) {
    next
  }
  missing <- setdiff(selected_gsm, colnames(expression))
  if (length(missing)) {
    stop(accession, ": selected GSMs missing from matrix: ", paste(missing, collapse = ", "))
  }
  expression <- expression[, selected_gsm, drop = FALSE]

  q99 <- quantile(expression, 0.99, na.rm = TRUE)
  transformed <- expression
  if (max(expression, na.rm = TRUE) > 100 || q99 > 50) {
    transformed <- log2(pmax(transformed, 0) + 1)
    transformed_flag <- TRUE
  } else {
    transformed_flag <- FALSE
  }
  normalized <- normalizeBetweenArrays(transformed, method = "quantile")
  if (is.null(rownames(normalized))) {
    rownames(normalized) <- rownames(expression)
  }

  annot <- read_annotation(platform)
  cat(
    accession,
    "matching probe IDs:",
    sum(annot$ID %in% rownames(normalized)),
    "\n"
  )
  probe_gene <- annot[
    annot$ID %in% rownames(normalized) &
      !is.na(annot[["Gene symbol"]]) &
      nzchar(annot[["Gene symbol"]]),
    ,
    drop = FALSE
  ]
  symbols <- strsplit(probe_gene[["Gene symbol"]], "///", fixed = TRUE)
  probe_gene <- data.frame(
    probe = rep(probe_gene$ID, lengths(symbols)),
    gene = trimws(unlist(symbols, use.names = FALSE)),
    stringsAsFactors = FALSE
  )
  probe_gene <- probe_gene[nzchar(probe_gene$gene), , drop = FALSE]
  alias_map <- c(
    MARCH5 = "MARCHF5",
    PARK2 = "PRKN",
    COX1 = "MT-CO1",
    MTCO1 = "MT-CO1"
  )
  alias_index <- match(probe_gene$gene, names(alias_map))
  probe_gene$gene[!is.na(alias_index)] <- alias_map[alias_index[!is.na(alias_index)]]
  probe_gene <- unique(probe_gene)

  probe_mean <- rowMeans(normalized, na.rm = TRUE)
  probe_gene$probe_mean <- probe_mean[
    match(probe_gene$probe, names(probe_mean))
  ]
  probe_gene <- probe_gene[!is.na(probe_gene$probe_mean), , drop = FALSE]
  probe_gene <- probe_gene[
    order(probe_gene$gene, -probe_gene$probe_mean, probe_gene$probe),
    ,
    drop = FALSE
  ]
  selected_probe <- probe_gene[!duplicated(probe_gene$gene), , drop = FALSE]

  gene_matrix <- normalized[
    match(selected_probe$probe, rownames(normalized)),
    ,
    drop = FALSE
  ]
  rownames(gene_matrix) <- selected_probe$gene
  gene_matrix <- gene_matrix[!duplicated(rownames(gene_matrix)), , drop = FALSE]

  output_path <- file.path(outdir, paste0(accession, "_gene_expression.tsv.gz"))
  output_table <- data.frame(
    gene = rownames(gene_matrix),
    gene_matrix,
    check.names = FALSE
  )
  con <- gzfile(output_path, "wt")
  write.table(
    output_table,
    file = con,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )
  close(con)

  mapping_path <- file.path(
    outdir,
    "mapping",
    paste0(accession, "_", platform, "_selected_probes.tsv")
  )
  write.table(
    selected_probe,
    file = mapping_path,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )

  targets <- c("MTHFD2", "ME2", "PYCR1", "CAT", "SOD2", "GPX4")
  target_status <- data.frame(
    accession = accession,
    platform = platform,
    gene = targets,
    present = targets %in% rownames(gene_matrix),
    stringsAsFactors = FALSE
  )

  normalization_audit[[accession]] <- data.frame(
    accession = accession,
    platform = platform,
    selected_samples = ncol(normalized),
    input_probes = nrow(expression),
    mapped_genes = nrow(gene_matrix),
    log2_transformed = transformed_flag,
    input_max = max(expression, na.rm = TRUE),
    input_q99 = unname(q99),
    output_min = min(gene_matrix, na.rm = TRUE),
    output_max = max(gene_matrix, na.rm = TRUE),
    stringsAsFactors = FALSE
  )
  mapping_audit[[accession]] <- target_status
}

normalization_audit <- do.call(rbind, normalization_audit)
mapping_audit <- do.call(rbind, mapping_audit)
write.table(
  normalization_audit,
  file = file.path(outdir, "normalization_audit.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
write.table(
  mapping_audit,
  file = file.path(outdir, "candidate_gene_coverage.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
print(normalization_audit)
print(mapping_audit)
