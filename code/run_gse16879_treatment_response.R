#!/usr/bin/env Rscript

dir.create("outputs/treatment_response", recursive = TRUE, showWarnings = FALSE)
dir.create("outputs/figures", recursive = TRUE, showWarnings = FALSE)

suppressPackageStartupMessages({
  library(ggplot2)
  library(pROC)
})

expression <- read.delim(
  gzfile("data/processed_treatment/GSE16879_gene_expression.tsv.gz"),
  check.names = FALSE
)
selection <- read.delim(
  "outputs/sample_selection/sample_selection_treatment.tsv",
  check.names = FALSE,
  fileEncoding = "UTF-8-BOM"
)
selection <- selection[toupper(selection$included) == "TRUE", , drop = FALSE]

genes <- c("MTHFD2", "ME2")
matrix <- as.matrix(
  expression[match(genes, expression[[1L]]), -1L, drop = FALSE]
)
storage.mode(matrix) <- "double"
rownames(matrix) <- genes
colnames(matrix) <- names(expression)[-1L]
matrix <- matrix[, selection$gsm, drop = FALSE]
matrix <- t(scale(t(matrix), center = TRUE, scale = TRUE))

sample_table <- data.frame(
  gsm = selection$gsm,
  title = selection$title,
  stringsAsFactors = FALSE
)
sample_table$participant <- sub("_(beforeT|afterT)$", "", sample_table$title)
sample_table$time <- ifelse(
  grepl("_beforeT$", sample_table$title),
  "Before",
  "After"
)
sample_table$response <- ifelse(
  grepl("^UCR", sample_table$title),
  "Responder",
  "Non-responder"
)
sample_table$MTHFD2 <- matrix["MTHFD2", sample_table$gsm]
sample_table$ME2 <- matrix["ME2", sample_table$gsm]
sample_table$axis <- sample_table$MTHFD2 - sample_table$ME2

long <- reshape(
  sample_table[, c("participant", "response", "time", "MTHFD2", "ME2", "axis")],
  varying = c("MTHFD2", "ME2", "axis"),
  v.names = "value",
  timevar = "metric",
  times = c("MTHFD2", "ME2", "axis"),
  idvar = c("participant", "response", "time"),
  direction = "long"
)
row.names(long) <- NULL

write.table(
  long,
  "outputs/treatment_response/GSE16879_treatment_values.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

paired_table <- reshape(
  sample_table[, c("participant", "response", "time", "MTHFD2", "ME2", "axis")],
  idvar = c("participant", "response"),
  timevar = "time",
  direction = "wide"
)
names(paired_table) <- sub("^MTHFD2\\.", "MTHFD2_", names(paired_table))
names(paired_table) <- sub("^ME2\\.", "ME2_", names(paired_table))
names(paired_table) <- sub("^axis\\.", "axis_", names(paired_table))

bh_adjust <- function(p_values) {
  p.adjust(p_values, method = "BH")
}

paired_rows <- list()
for (group_name in c("All", "Responder", "Non-responder")) {
  data <- paired_table
  if (group_name != "All") {
    data <- data[data$response == group_name, , drop = FALSE]
  }
  for (metric in c("MTHFD2", "ME2", "axis")) {
    before <- data[[paste0(metric, "_Before")]]
    after <- data[[paste0(metric, "_After")]]
    test <- wilcox.test(before, after, paired = TRUE, exact = TRUE)
    paired_rows[[length(paired_rows) + 1L]] <- data.frame(
      group = group_name,
      metric = metric,
      n_pairs = nrow(data),
      before_mean = mean(before),
      after_mean = mean(after),
      mean_change = mean(after - before),
      median_change = median(after - before),
      wilcoxon_v = unname(test$statistic),
      p_value = test$p.value
    )
  }
}
paired <- do.call(rbind, paired_rows)
paired$bh_fdr <- ave(
  paired$p_value,
  paired$group,
  FUN = bh_adjust
)
write.table(
  paired,
  "outputs/treatment_response/GSE16879_paired_tests.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

group_rows <- list()
for (metric in c("MTHFD2", "ME2", "axis")) {
  before_test <- wilcox.test(
    paired_table[[paste0(metric, "_Before")]] ~ paired_table$response,
    exact = TRUE
  )
  after_test <- wilcox.test(
    paired_table[[paste0(metric, "_After")]] ~ paired_table$response,
    exact = TRUE
  )
  change_test <- wilcox.test(
    paired_table[[paste0(metric, "_After")]] -
      paired_table[[paste0(metric, "_Before")]] ~ paired_table$response,
    exact = TRUE
  )
  group_rows[[length(group_rows) + 1L]] <- data.frame(
    metric = metric,
    responders = sum(paired_table$response == "Responder"),
    non_responders = sum(paired_table$response == "Non-responder"),
    baseline_p = before_test$p.value,
    post_treatment_p = after_test$p.value,
    change_p = change_test$p.value
  )
}
group_tests <- do.call(rbind, group_rows)
group_tests$baseline_bh <- bh_adjust(group_tests$baseline_p)
group_tests$post_treatment_bh <- bh_adjust(group_tests$post_treatment_p)
group_tests$change_bh <- bh_adjust(group_tests$change_p)
write.table(
  group_tests,
  "outputs/treatment_response/GSE16879_response_group_tests.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

response_factor <- factor(
  paired_table$response,
  levels = c("Non-responder", "Responder")
)
baseline_roc <- roc(
  response_factor,
  -paired_table$axis_Before,
  levels = levels(response_factor),
  direction = "<",
  quiet = TRUE
)
baseline_ci <- ci.auc(baseline_roc, method = "bootstrap", boot.n = 2000)
prediction <- data.frame(
  endpoint = "Lower baseline axis predicting infliximab response",
  score_definition = "-1 x baseline MTHFD2-ME2 axis",
  responders = sum(response_factor == "Responder"),
  non_responders = sum(response_factor == "Non-responder"),
  auc = as.numeric(auc(baseline_roc)),
  auc_ci_lower = as.numeric(baseline_ci[1L]),
  auc_ci_upper = as.numeric(baseline_ci[3L])
)
write.table(
  prediction,
  "outputs/treatment_response/GSE16879_baseline_response_auc.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

long$metric <- factor(long$metric, levels = c("MTHFD2", "ME2", "axis"))
long$time <- factor(long$time, levels = c("Before", "After"))
long$response <- factor(
  long$response,
  levels = c("Responder", "Non-responder")
)
plot <- ggplot(
  long,
  aes(time, value, group = participant, color = response)
) +
  geom_line(alpha = 0.45, linewidth = 0.55) +
  geom_point(size = 1.7, alpha = 0.8) +
  stat_summary(
    aes(group = response),
    fun = mean,
    geom = "line",
    linewidth = 1.4
  ) +
  facet_wrap(
    ~metric,
    scales = "free_y",
    labeller = as_labeller(c(
      MTHFD2 = "MTHFD2",
      ME2 = "ME2",
      axis = "MTHFD2 - ME2"
    ))
  ) +
  scale_color_manual(
    values = c(Responder = "#B24C57", `Non-responder` = "#4E6E8E")
  ) +
  labs(
    x = NULL,
    y = "Cohort-standardized expression",
    color = NULL,
    title = "GSE16879 paired UC biopsies before and after infliximab",
    subtitle = "Thick lines show response-group means"
  ) +
  theme_classic(base_size = 11)
ggsave(
  "outputs/figures/Figure9_infliximab_treatment_response.png",
  plot,
  width = 8.2,
  height = 4.6,
  dpi = 220
)

cat("Paired tests:\n")
print(paired)
cat("Response-group tests:\n")
print(group_tests)
cat("Baseline response prediction:\n")
print(prediction)
