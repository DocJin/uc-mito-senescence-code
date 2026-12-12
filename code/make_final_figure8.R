#!/usr/bin/env Rscript

dir.create("outputs/figures", recursive = TRUE, showWarnings = FALSE)

complete <- file.exists("outputs/single_cell/GSE116222_sample_pseudobulk.tsv") &&
  file.exists("outputs/single_cell/GSE125527_axis_tests.tsv")
suffix <- if (complete) "" else "_prefix"
out_suffix <- if (complete) "" else "_preliminary"

composition <- read.delim(
  "outputs/single_cell/GSE125527_rectum_patient_composition.tsv",
  check.names = FALSE
)
mthfd2_tests <- read.delim(
  paste0("outputs/single_cell/GSE125527_target_celltype_tests", suffix, ".tsv"),
  check.names = FALSE
)
axis_tests <- read.delim(
  paste0("outputs/single_cell/GSE125527_axis_tests", suffix, ".tsv"),
  check.names = FALSE
)
epithelial <- read.delim(
  paste0("outputs/single_cell/GSE116222_sample_pseudobulk", suffix, ".tsv"),
  check.names = FALSE
)

control_col <- "#5D7FA3"
case_col <- "#B24C57"
accent_col <- "#C58B32"

draw_composition <- function() {
  types <- c("B", "T", "NK", "M/DC", "unknown")
  columns <- paste0(types, "_proportion")
  values <- composition[, columns, drop = FALSE] * 100
  groups <- factor(
    composition$disease,
    levels = c("healthy", "diseased"),
    labels = c("Control", "UC")
  )
  positions <- c(
    seq(1, by = 2.4, length.out = length(types))) - 0.23
  positions_uc <- positions + 0.46
  plot(
    NA,
    xlim = c(0.4, max(positions_uc) + 0.8),
    ylim = c(0, max(values, na.rm = TRUE) * 1.12),
    xaxt = "n",
    xlab = "",
    ylab = "Cells per donor (%)",
    main = "A  Rectal CD45+ composition",
    cex.main = 1.05,
    bty = "l"
  )
  for (index in seq_along(types)) {
    control_values <- values[groups == "Control", index]
    case_values <- values[groups == "UC", index]
    boxplot(
      control_values,
      at = positions[index],
      add = TRUE,
      axes = FALSE,
      width = 0.38,
      col = adjustcolor(control_col, 0.38),
      border = control_col,
      outline = FALSE
    )
    boxplot(
      case_values,
      at = positions_uc[index],
      add = TRUE,
      axes = FALSE,
      width = 0.38,
      col = adjustcolor(case_col, 0.38),
      border = case_col,
      outline = FALSE
    )
    points(
      jitter(rep(positions[index], length(control_values)), 0.035),
      control_values,
      pch = 16,
      cex = 0.55,
      col = adjustcolor(control_col, 0.72)
    )
    points(
      jitter(rep(positions_uc[index], length(case_values)), 0.035),
      case_values,
      pch = 16,
      cex = 0.55,
      col = adjustcolor(case_col, 0.72)
    )
  }
  axis(1, at = (positions + positions_uc) / 2, labels = types, tick = FALSE)
  legend(
    "topright",
    legend = c("Control", "UC"),
    fill = adjustcolor(c(control_col, case_col), 0.38),
    border = c(control_col, case_col),
    bty = "n",
    cex = 0.78
  )
}

draw_mthfd2 <- function() {
  rows <- mthfd2_tests[mthfd2_tests$gene == "MTHFD2", ]
  rows <- rows[order(rows$case_mean, decreasing = TRUE), ]
  ylim <- range(c(rows$case_mean, rows$control_mean, 0)) * 1.18
  mids <- barplot(
    rbind(rows$control_mean, rows$case_mean),
    beside = TRUE,
    col = c(control_col, case_col),
    border = NA,
    ylim = ylim,
    ylab = "Mean pseudobulk log1p(CP10K)",
    main = "B  MTHFD2 by immune cell type",
    cex.main = 1.05,
    names.arg = rows$cell_type,
    las = 1
  )
  legend(
    "topright",
    legend = c("Control", "UC"),
    fill = c(control_col, case_col),
    border = NA,
    bty = "n",
    cex = 0.78
  )
  text(
    colMeans(mids),
    pmax(rows$case_mean, rows$control_mean) + diff(ylim) * 0.035,
    labels = paste0("FDR ", formatC(rows$bh_fdr, format = "e", digits = 1)),
    cex = 0.62,
    col = "grey30"
  )
}

draw_axis <- function() {
  rows <- axis_tests[order(axis_tests$mean_difference), ]
  colors <- ifelse(rows$mean_difference > 0, case_col, control_col)
  par(mar = c(4.2, 5.2, 2.2, 1))
  barplot(
    rows$mean_difference,
    names.arg = rows$cell_type,
    horiz = TRUE,
    col = adjustcolor(colors, 0.72),
    border = NA,
    xlab = "UC - control MTHFD2-ME2 score",
    main = "C  Immune-cell MTHFD2-ME2 axis",
    cex.main = 1.05,
    las = 1
  )
  abline(v = 0, col = "grey35", lwd = 0.8)
  usr <- par("usr")
  text(
    rep(usr[2] * 0.97, nrow(rows)),
    seq(0.7, by = 1.2, length.out = nrow(rows)),
    labels = paste0("FDR ", formatC(rows$bh_fdr, format = "e", digits = 1)),
    adj = c(1, 0.5),
    cex = 0.64,
    col = "grey30"
  )
}

draw_epithelial <- function() {
  epithelial$experiment <- substr(epithelial$sample_id, 1, 1)
  has_me2 <- "ME2_log1p_cp10k" %in% names(epithelial) &&
    any(epithelial$ME2_log1p_cp10k > 0, na.rm = TRUE)
  metric <- if (has_me2) {
    epithelial$axis <- epithelial$MTHFD2_log1p_cp10k -
      epithelial$ME2_log1p_cp10k
    epithelial$axis
  } else {
    epithelial$MTHFD2_log1p_cp10k
  }
  condition <- factor(
    epithelial$condition,
    levels = c("Healthy", "UC_non_inflamed", "UC_inflamed"),
    labels = c("Healthy", "UC\nnon-inflamed", "UC\ninflamed")
  )
  plot(
    NA,
    xlim = c(0.6, 3.4),
    ylim = range(metric) * c(0.92, 1.08),
    xaxt = "n",
    xlab = "",
    ylab = if (has_me2) {
      "MTHFD2 - ME2 log1p(CP10K)"
    } else {
      "MTHFD2 log1p(CP10K)"
    },
    main = if (has_me2) {
      "D  Epithelial MTHFD2-ME2 axis"
    } else {
      "D  Epithelial MTHFD2 (prefix)"
    },
    cex.main = 1.05,
    bty = "l"
  )
  axis(1, at = 1:3, labels = levels(condition), tick = FALSE)
  for (experiment in unique(epithelial$experiment)) {
    index <- epithelial$experiment == experiment
    order_index <- order(match(condition[index], levels(condition)))
    lines(
      1:3,
      metric[index][order_index],
      col = adjustcolor("grey35", 0.55),
      lwd = 1.2
    )
    points(
      1:3,
      metric[index][order_index],
      pch = 21,
      bg = accent_col,
      col = "white",
      cex = 1.2
    )
  }
}

file_name <- paste0(
  "outputs/figures/Figure8_single_cell",
  out_suffix,
  ".png"
)
png(file_name, width = 2400, height = 1900, res = 240)
layout(matrix(c(1, 2, 3, 4), nrow = 2, byrow = TRUE))
par(
  family = "sans",
  mar = c(4.2, 4.8, 2.2, 1.0),
  cex.axis = 0.78,
  cex.lab = 0.88,
  mgp = c(2.5, 0.65, 0)
)
draw_composition()
draw_mthfd2()
draw_axis()
draw_epithelial()
dev.off()

cat("Wrote", file_name, "\n")
