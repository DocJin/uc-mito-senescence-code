#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) {
  stop("Usage: audit_series_matrices.R <matrix-dir> <selection-file>")
}

matrix_dir <- normalizePath(args[[1L]], mustWork = TRUE)
selection_file <- normalizePath(args[[2L]], mustWork = TRUE)
outdir <- file.path(dirname(matrix_dir), "..", "..", "outputs", "matrix_audit")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

selection <- read.delim(
  selection_file,
  check.names = FALSE,
  fileEncoding = "UTF-8-BOM"
)
target_accessions <- c(
  "GSE75214", "GSE87466", "GSE38713",
  "GSE179285", "GSE16879"
)

parse_series_matrix <- function(path, accession) {
  con <- gzfile(path, "rt")
  on.exit(close(con))
  lines <- readLines(con, warn = FALSE)

  begin <- grep("^!series_matrix_table_begin", lines)
  end <- grep("^!series_matrix_table_end", lines)
  if (length(begin) != 1L || length(end) != 1L) {
    stop(accession, ": could not locate matrix begin/end markers")
  }

  gsm_line <- grep("^!Sample_geo_accession", lines, value = TRUE)
  if (length(gsm_line) != 1L) {
    stop(accession, ": could not locate sample accession row")
  }
  gsm_fields <- scan(
    text = gsm_line,
    what = character(),
    sep = "\t",
    quote = "\"",
    quiet = TRUE
  )
  gsm <- gsm_fields[-1L]
  gsm <- gsub("^\"|\"$", "", gsm)

  table_lines <- lines[(begin + 1L):(end - 1L)]
  table <- read.delim(
    text = table_lines,
    header = TRUE,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  if (ncol(table) != length(gsm) + 1L) {
    stop(
      accession, ": sample count mismatch: matrix=", ncol(table) - 1L,
      ", metadata=", length(gsm)
    )
  }

  values <- as.matrix(table[, -1L, drop = FALSE])
  storage.mode(values) <- "double"
  included_gsm <- selection$gsm[
    selection$accession == accession & toupper(selection$included) == "TRUE"
  ]

  data.frame(
    accession = accession,
    matrix_rows = nrow(table),
    matrix_samples = ncol(table) - 1L,
    metadata_samples = length(gsm),
    selected_samples = length(included_gsm),
    selected_missing_from_matrix = sum(!included_gsm %in% gsm),
    na_fraction = mean(is.na(values)),
    min_value = suppressWarnings(min(values, na.rm = TRUE)),
    max_value = suppressWarnings(max(values, na.rm = TRUE)),
    row_sd_median = median(apply(values, 1L, sd, na.rm = TRUE)),
    stringsAsFactors = FALSE
  )
}

audit <- list()
for (accession in target_accessions) {
  path <- file.path(matrix_dir, paste0(accession, "_series_matrix.txt.gz"))
  if (!file.exists(path)) {
    audit[[accession]] <- data.frame(
      accession = accession,
      matrix_rows = NA_integer_,
      matrix_samples = NA_integer_,
      metadata_samples = NA_integer_,
      selected_samples = sum(
        selection$accession == accession & toupper(selection$included) == "TRUE"
      ),
      selected_missing_from_matrix = NA_integer_,
      na_fraction = NA_real_,
      min_value = NA_real_,
      max_value = NA_real_,
      row_sd_median = NA_real_,
      stringsAsFactors = FALSE
    )
    next
  }
  audit[[accession]] <- parse_series_matrix(path, accession)
}

audit <- do.call(rbind, audit)
output <- file.path(outdir, "matrix_audit.tsv")
write.table(
  audit,
  file = output,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
print(audit)
cat("Wrote:", output, "\n")
