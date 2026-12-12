#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(ggplot2))

expr <- read.delim(
  gzfile("data/processed/GSE75214_gene_expression.tsv.gz"),
  check.names = FALSE
)
selection <- read.delim(
  "outputs/sample_selection/sample_selection_included.tsv",
  check.names = FALSE,
  fileEncoding = "UTF-8-BOM"
)
selection <- selection[selection$accession == "GSE75214", ]

matrix <- as.matrix(expr[match(c("MTHFD2", "ME2"), expr[[1L]]), -1L])
storage.mode(matrix) <- "double"
rownames(matrix) <- c("MTHFD2", "ME2")
colnames(matrix) <- names(expr)[-1L]
matrix <- matrix[, selection$gsm, drop = FALSE]
matrix <- t(scale(t(matrix), center = TRUE, scale = TRUE))

state <- ifelse(
  selection$diagnosis == "Control",
  "Control",
  ifelse(grepl("inactive", selection$title, ignore.case = TRUE),
         "UC inactive", "UC active")
)
state <- factor(state, levels = c("Control", "UC inactive", "UC active"))

frame <- data.frame(
  gsm = selection$gsm,
  state = state,
  MTHFD2 = matrix["MTHFD2", ],
  ME2 = matrix["ME2", ],
  score = matrix["MTHFD2", ] - matrix["ME2", ]
)

summary_rows <- list()
pair_rows <- list()
for (variable in c("MTHFD2", "ME2", "score")) {
  test <- kruskal.test(frame[[variable]] ~ frame$state)
  for (state_value in levels(frame$state)) {
    values <- frame[[variable]][frame$state == state_value]
    summary_rows[[length(summary_rows) + 1L]] <- data.frame(
      variable = variable,
      state = state_value,
      n = length(values),
      median = median(values),
      q1 = quantile(values, 0.25),
      q3 = quantile(values, 0.75),
      kruskal_p = test$p.value
    )
  }
  pair <- pairwise.wilcox.test(
    frame[[variable]],
    frame$state,
    p.adjust.method = "BH",
    exact = FALSE
  )$p.value
  for (i in seq_len(nrow(pair))) {
    for (j in seq_len(ncol(pair))) {
      if (!is.na(pair[i, j])) {
        pair_rows[[length(pair_rows) + 1L]] <- data.frame(
          variable = variable,
          group1 = rownames(pair)[i],
          group2 = colnames(pair)[j],
          bh_p = pair[i, j]
        )
      }
    }
  }
}

summary <- do.call(rbind, summary_rows)
pairs <- do.call(rbind, pair_rows)
dir.create("outputs/activity_state", recursive = TRUE, showWarnings = FALSE)
write.table(
  frame,
  "outputs/activity_state/GSE75214_activity_values.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
write.table(
  summary,
  "outputs/activity_state/GSE75214_activity_summary.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
write.table(
  pairs,
  "outputs/activity_state/GSE75214_activity_pairwise.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

long <- rbind(
  data.frame(state = frame$state, variable = "MTHFD2", value = frame$MTHFD2),
  data.frame(state = frame$state, variable = "ME2", value = frame$ME2),
  data.frame(state = frame$state, variable = "MTHFD2 - ME2 score", value = frame$score)
)
plot <- ggplot(long, aes(state, value, fill = state)) +
  geom_boxplot(width = 0.65, outlier.shape = 16, alpha = 0.75) +
  facet_wrap(~variable, ncol = 3) +
  scale_fill_manual(values = c(
    "Control" = "#8DA0CB",
    "UC inactive" = "#A6D854",
    "UC active" = "#E78AC3"
  )) +
  labs(
    x = NULL,
    y = "Cohort-standardized expression",
    title = "GSE75214 disease-activity analysis"
  ) +
  theme_bw(base_size = 11) +
  theme(legend.position = "none")
ggsave(
  "outputs/activity_state/Figure7D_GSE75214_activity.png",
  plot,
  width = 9,
  height = 4,
  dpi = 220
)

print(summary)
print(pairs)
cat("Wrote GSE75214 activity analysis\n")
