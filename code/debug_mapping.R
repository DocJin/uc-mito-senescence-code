la <- readLines(gzfile("data/geo/platforms/GPL6244.annot.gz"))
b <- grep("^!platform_table_begin", la)
e <- grep("^!platform_table_end", la)
a <- read.delim(text = la[(b + 1):(e - 1)], check.names = FALSE, stringsAsFactors = FALSE)

lm <- readLines(gzfile("data/geo/matrix/GSE75214_series_matrix.txt.gz"))
mb <- grep("^!series_matrix_table_begin", lm)
me <- grep("^!series_matrix_table_end", lm)
m <- read.delim(text = lm[(mb + 1):(me - 1)], check.names = FALSE, stringsAsFactors = FALSE)

cat("annotation rows:", nrow(a), "\n")
cat("matrix rows:", nrow(m), "\n")
cat("intersection:", sum(a[["ID"]] %in% m[[1]]), "\n")
cat("nonempty symbols:", sum(nzchar(a[["Gene symbol"]])), "\n")

matched <- a[a[["ID"]] %in% m[[1]] & nzchar(a[["Gene symbol"]]), c("ID", "Gene symbol")]
print(head(matched, 5))
print(head(m[[1]], 5))

suppressPackageStartupMessages(library(limma))
expr <- as.matrix(m[, -1, drop = FALSE])
storage.mode(expr) <- "double"
rownames(expr) <- m[[1]]
norm <- normalizeBetweenArrays(expr, method = "quantile")
cat("rownames before:", length(rownames(expr)), "\n")
cat("rownames after:", length(rownames(norm)), "\n")

probe_gene <- a[
  a[["ID"]] %in% rownames(norm) & nzchar(a[["Gene symbol"]]),
  c("ID", "Gene symbol"),
  drop = FALSE
]
symbols <- strsplit(probe_gene[["Gene symbol"]], "///", fixed = TRUE)
expanded <- data.frame(
  probe = rep(probe_gene[["ID"]], lengths(symbols)),
  gene = trimws(unlist(symbols, use.names = FALSE)),
  stringsAsFactors = FALSE
)
cat("probe_gene rows:", nrow(probe_gene), "\n")
cat("expanded rows:", nrow(expanded), "\n")
probe_mean <- rowMeans(norm, na.rm = TRUE)
cat("probe mean names:", length(names(probe_mean)), "\n")
cat("first mean names:", paste(head(names(probe_mean), 5), collapse = ","), "\n")
cat("first mean values:", paste(head(probe_mean, 5), collapse = ","), "\n")
cat("first probe ids:", paste(head(expanded[["probe"]], 5), collapse = ","), "\n")
cat("first probe in names:", expanded[["probe"]][1] %in% names(probe_mean), "\n")
cat("match result:", match(expanded[["probe"]][1], names(probe_mean)), "\n")
expanded[["probe_mean"]] <- probe_mean[expanded[["probe"]]]
cat("mapped probe means:", sum(!is.na(expanded[["probe_mean"]])), "\n")
print(head(expanded, 5))
