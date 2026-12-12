#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(ggplot2))

selection <- read.delim(
  "outputs/sample_selection/sample_selection_included.tsv",
  check.names = FALSE,
  fileEncoding = "UTF-8-BOM"
)
accessions <- c("GSE75214", "GSE87466", "GSE38713", "GSE179285", "GSE16879")
score_rows <- list()
variance_rows <- list()

for (accession in accessions) {
  path <- file.path(
    "data/processed",
    paste0(accession, "_gene_expression.tsv.gz")
  )
  data <- read.delim(gzfile(path), check.names = FALSE)
  matrix <- as.matrix(data[, -1L, drop = FALSE])
  storage.mode(matrix) <- "double"
  rownames(matrix) <- data[[1L]]
  meta <- selection[selection$accession == accession, ]
  matrix <- matrix[, meta$gsm, drop = FALSE]

  variance <- apply(matrix, 1L, var, na.rm = TRUE)
  keep <- order(variance, decreasing = TRUE)[seq_len(min(2000L, length(variance)))]
  pca <- prcomp(t(matrix[keep, , drop = FALSE]), scale. = TRUE, center = TRUE)
  scores <- data.frame(
    accession = accession,
    gsm = rownames(pca$x),
    PC1 = pca$x[, 1L],
    PC2 = pca$x[, 2L],
    stringsAsFactors = FALSE
  )
  scores$diagnosis <- meta$diagnosis[match(scores$gsm, meta$gsm)]
  scores$state <- meta$inflammation[match(scores$gsm, meta$gsm)]
  if (accession == "GSE75214") {
    scores$group <- ifelse(
      scores$diagnosis == "Control",
      "Control",
      ifelse(grepl("inactive", meta$title[match(scores$gsm, meta$gsm)], ignore.case = TRUE),
             "UC inactive", "UC active")
    )
  } else {
    scores$group <- scores$diagnosis
  }
  score_rows[[accession]] <- scores

  percent <- 100 * pca$sdev^2 / sum(pca$sdev^2)
  variance_rows[[accession]] <- data.frame(
    accession = accession,
    PC1_percent = percent[1L],
    PC2_percent = percent[2L]
  )
}

scores <- do.call(rbind, score_rows)
variance <- do.call(rbind, variance_rows)
variance$label <- sprintf(
  "%s\nPC1 %.1f%% | PC2 %.1f%%",
  variance$accession,
  variance$PC1_percent,
  variance$PC2_percent
)
label_map <- setNames(variance$label, variance$accession)
scores$facet <- factor(label_map[scores$accession], levels = variance$label)

plot <- ggplot(scores, aes(PC1, PC2, color = group)) +
  geom_hline(yintercept = 0, color = "grey85") +
  geom_vline(xintercept = 0, color = "grey85") +
  geom_point(size = 1.8, alpha = 0.8) +
  facet_wrap(~facet, scales = "free", ncol = 3) +
  labs(
    x = "PC1",
    y = "PC2",
    color = NULL,
    title = "Cohort-specific PCA of selected mucosal samples",
    subtitle = "Top 2,000 variable genes; cohorts analyzed independently"
  ) +
  theme_bw(base_size = 11)

ggsave(
  "outputs/figures/Figure2_cohort_PCA.png",
  plot,
  width = 11,
  height = 7,
  dpi = 220
)

cat("Wrote cohort PCA figure\n")
