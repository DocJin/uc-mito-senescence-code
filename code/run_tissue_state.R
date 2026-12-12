#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) {
  stop(
    "Usage: run_tissue_state.R ",
    "<processed-dir> <selection-file> <outdir>"
  )
}

processed_dir <- normalizePath(args[[1L]], mustWork = TRUE)
selection_file <- normalizePath(args[[2L]], mustWork = TRUE)
outdir <- args[[3L]]
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

suppressPackageStartupMessages(library(ggplot2))

selection <- read.delim(
  selection_file,
  check.names = FALSE,
  fileEncoding = "UTF-8-BOM"
)
selection <- selection[toupper(selection$included) == "TRUE", , drop = FALSE]

read_genes <- function(accession) {
  path <- file.path(processed_dir, paste0(accession, "_gene_expression.tsv.gz"))
  data <- read.delim(gzfile(path), check.names = FALSE)
  matrix <- as.matrix(
    data[match(c("MTHFD2", "ME2"), data[[1L]]), -1L, drop = FALSE]
  )
  storage.mode(matrix) <- "double"
  rownames(matrix) <- c("MTHFD2", "ME2")
  colnames(matrix) <- names(data)[-1L]
  matrix
}

group_orders <- list(
  GSE38713 = c("Control", "remission", "active_non_involved", "active_involved"),
  GSE179285 = c("Control", "Uninflamed", "Inflamed")
)

long_rows <- list()
summary_rows <- list()
pair_rows <- list()

for (accession in names(group_orders)) {
  matrix <- read_genes(accession)
  meta <- selection[selection$accession == accession, , drop = FALSE]
  matrix <- matrix[, meta$gsm, drop = FALSE]
  matrix <- t(scale(t(matrix), center = TRUE, scale = TRUE))
  score <- matrix["MTHFD2", ] - matrix["ME2", ]

  state <- if (accession == "GSE179285") {
    ifelse(meta$diagnosis == "Control", "Control", meta$inflammation)
  } else {
    ifelse(meta$diagnosis == "Control", "Control", meta$inflammation)
  }

  frame <- data.frame(
    accession = accession,
    gsm = meta$gsm,
    state = factor(state, levels = group_orders[[accession]]),
    MTHFD2 = matrix["MTHFD2", ],
    ME2 = matrix["ME2", ],
    score = score,
    stringsAsFactors = FALSE
  )
  long_rows[[accession]] <- frame

  for (variable in c("MTHFD2", "ME2", "score")) {
    test <- kruskal.test(frame[[variable]] ~ frame$state)
    for (state_value in levels(frame$state)) {
      values <- frame[[variable]][frame$state == state_value]
      summary_rows[[length(summary_rows) + 1L]] <- data.frame(
        accession = accession,
        variable = variable,
        state = state_value,
        n = length(values),
        median = median(values),
        q1 = quantile(values, 0.25),
        q3 = quantile(values, 0.75),
        kruskal_p = test$p.value,
        stringsAsFactors = FALSE
      )
    }
    pairs <- pairwise.wilcox.test(
      frame[[variable]],
      frame$state,
      p.adjust.method = "BH",
      exact = FALSE
    )$p.value
    for (i in seq_len(nrow(pairs))) {
      for (j in seq_len(ncol(pairs))) {
        if (!is.na(pairs[i, j])) {
          pair_rows[[length(pair_rows) + 1L]] <- data.frame(
            accession = accession,
            variable = variable,
            group1 = rownames(pairs)[i],
            group2 = colnames(pairs)[j],
            bh_p = pairs[i, j],
            stringsAsFactors = FALSE
          )
        }
      }
    }
  }
}

long <- do.call(rbind, long_rows)
summary <- do.call(rbind, summary_rows)
summary$kruskal_bh <- ave(
  summary$kruskal_p,
  summary$accession,
  FUN = function(x) p.adjust(unique(x), method = "BH")[match(x, unique(x))]
)

pairs <- do.call(rbind, pair_rows)

write.table(
  long,
  file = file.path(outdir, "tissue_state_values.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
write.table(
  summary,
  file = file.path(outdir, "tissue_state_summary.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
write.table(
  pairs,
  file = file.path(outdir, "tissue_state_pairwise.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

long_plot <- long
long_plot$state <- gsub("_", " ", long_plot$state)
long_plot$state <- factor(
  long_plot$state,
  levels = unique(gsub("_", " ", c(
    group_orders$GSE38713,
    group_orders$GSE179285
  )))
)
plot_data <- rbind(
  data.frame(
    accession = long_plot$accession,
    state = long_plot$state,
    variable = "MTHFD2",
    value = long_plot$MTHFD2
  ),
  data.frame(
    accession = long_plot$accession,
    state = long_plot$state,
    variable = "ME2",
    value = long_plot$ME2
  ),
  data.frame(
    accession = long_plot$accession,
    state = long_plot$state,
    variable = "MTHFD2 - ME2 score",
    value = long_plot$score
  )
)

plot <- ggplot(plot_data, aes(state, value, fill = state)) +
  geom_boxplot(outlier.shape = 16, width = 0.68, alpha = 0.75) +
  facet_grid(variable ~ accession, scales = "free_x", space = "free_x") +
  scale_fill_manual(
    values = c(
      "Control" = "#8DA0CB",
      "remission" = "#A6D854",
      "active non involved" = "#FFD92F",
      "active involved" = "#E78AC3",
      "Uninflamed" = "#66C2A5",
      "Inflamed" = "#FC8D62"
    )
  ) +
  labs(
    x = NULL,
    y = "Cohort-standardized expression",
    title = "Mucosal tissue-state analysis"
  ) +
  theme_bw(base_size = 11) +
  theme(
    axis.text.x = element_text(angle = 30, hjust = 1),
    legend.position = "none"
  )
ggsave(
  file.path(outdir, "Figure7_tissue_states.png"),
  plot,
  width = 9,
  height = 7,
  dpi = 220
)

print(summary)
cat("Wrote tissue-state results to:", normalizePath(outdir), "\n")
