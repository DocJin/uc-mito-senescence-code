#!/usr/bin/env Rscript

dir.create("outputs/figures", recursive = TRUE, showWarnings = FALSE)

draw_box <- function(
  xleft,
  ybottom,
  xright,
  ytop,
  title,
  body,
  fill = "#EEF3F6",
  border = "#46616E",
  title_cex = 1.0,
  body_cex = 0.72
) {
  rect(
    xleft,
    ybottom,
    xright,
    ytop,
    col = fill,
    border = border,
    lwd = 1.2
  )
  text(
    (xleft + xright) / 2,
    ytop - 0.055,
    title,
    font = 2,
    cex = title_cex,
    col = "#24343B"
  )
  text(
    (xleft + xright) / 2,
    (ybottom + ytop) / 2 - 0.035,
    body,
    cex = body_cex,
    col = "#364850",
    xpd = NA
  )
}

arrow_label <- function(x0, y0, x1, y1, label = NULL) {
  arrows(
    x0,
    y0,
    x1,
    y1,
    length = 0.09,
    lwd = 1.8,
    col = "#476370"
  )
  if (!is.null(label)) {
    text(
      (x0 + x1) / 2,
      (y0 + y1) / 2 + 0.055,
      label,
      cex = 0.70,
      col = "#4F6068"
    )
  }
}

file_name <- "outputs/figures/Figure1_study_design.png"
png(file_name, width = 2600, height = 1700, res = 220)
par(
  family = "sans",
  mar = c(0.3, 0.3, 1.2, 0.3),
  xaxs = "i",
  yaxs = "i"
)
plot.new()
plot.window(xlim = c(0, 1), ylim = c(0, 1))
title(
  "Study design: candidate transferability, tissue state, and cellular context",
  cex.main = 1.25,
  font.main = 2
)

draw_box(
  0.025, 0.64, 0.30, 0.90,
  "Discovery: three cohorts",
  "GSE75214   97 UC / 11 controls\nGSE87466   87 UC / 21 controls\nGSE38713   15 UC / 13 controls",
  fill = "#EAF1F4"
)
draw_box(
  0.025, 0.27, 0.30, 0.57,
  "Prespecified candidate space",
  "MitoCarta3.0 + HAGR\n68 genes; 67 detectable\n\nRandom-effects meta-analysis\n8 MSR-DEGs\n\nBootstrap stability\nLASSO + RF + SVM-RFE",
  fill = "#F2EEE7",
  border = "#8B704D"
)
draw_box(
  0.36, 0.45, 0.62, 0.82,
  "Focused candidate axis",
  "MTHFD2 high\nME2 low\n\nFrozen L2 logistic model\nMTHFD2 z - ME2 z context\n\nInternal validation\n200 outer bootstrap\nLeave-one-cohort-out",
  fill = "#F5EAEC",
  border = "#9A5962"
)
draw_box(
  0.68, 0.64, 0.975, 0.90,
  "Independent transport",
  "GSE193677   376 UC / 236 controls\nGSE179285   43 UC / 12 controls\nGSE16879   24 UC / 6 controls\n\nAUC, calibration, Brier, DCA",
  fill = "#EDF3EA",
  border = "#617A54"
)
draw_box(
  0.68, 0.27, 0.975, 0.57,
  "Tissue and single-cell context",
  "GSE38713 / GSE179285: local involvement\nGSE75214: activity gradient\nGSE125527: 7 UC / 8 donors\nGSE116222: 3 healthy / 3 + 3 UC",
  fill = "#EEF1F6",
  border = "#566E8D"
)

arrow_label(0.30, 0.77, 0.36, 0.68, "per-cohort limma")
arrow_label(0.30, 0.42, 0.36, 0.56, "meta + stability")
arrow_label(0.62, 0.69, 0.68, 0.77, "frozen score")
arrow_label(0.62, 0.55, 0.68, 0.45, "same candidate axis")

rect(
  0.18,
  0.075,
  0.82,
  0.19,
  col = "#F7F6F2",
  border = "#B9B3A8",
  lwd = 1
)
text(
  0.50,
  0.155,
  "Interpretation boundary",
  font = 2,
  cex = 0.95,
  col = "#403B34"
)
text(
  0.50,
  0.112,
  "Reproducible candidate axis and cellular context; limited calibration and transport do not establish a clinical biomarker.",
  cex = 0.78,
  col = "#4D4840"
)

dev.off()
cat("Wrote", file_name, "\n")
