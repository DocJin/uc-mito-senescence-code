#!/usr/bin/env Rscript
# Run one reproducible virtual knockout with scTenifoldKnk.

suppressPackageStartupMessages({
  library(data.table)
  library(scTenifoldKnk)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1) {
  stop("Usage: Rscript run_sctenifold_knockout.R <gene>")
}
target_gene <- args[[1]]

input_path <- file.path(
  "outputs",
  "strengthening",
  "virtual_knockout",
  "GSE116222_epithelial_800cells_1000genes.tsv"
)
outdir <- file.path("outputs", "strengthening", "virtual_knockout")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

frame <- data.table::fread(input_path)
genes <- frame[[1]]
counts <- as.matrix(frame[, -1, with = FALSE])
storage.mode(counts) <- "double"
counts <- round(counts)
rownames(counts) <- genes
if (!target_gene %in% rownames(counts)) {
  stop(sprintf("%s is absent from the input matrix", target_gene))
}

start_time <- Sys.time()
output <- scTenifoldKnk(
  countMatrix = counts,
  gKO = target_gene,
  transcriptomeWide = FALSE,
  qc = FALSE,
  qc_minLibSize = 100,
  qc_removeOutlierCells = TRUE,
  qc_minPCT = 0.05,
  qc_maxMTratio = 1,
  nc_lambda = 0,
  nc_nNet = 10,
  nc_nCells = 500,
  nc_nComp = 3,
  nc_scaleScores = TRUE,
  nc_symmetric = FALSE,
  nc_q = 0.9,
  td_K = 3,
  td_maxIter = 1000,
  td_maxError = 1e-5,
  td_nDecimal = 3,
  ma_nDim = 2,
  ma_method = "manifold",
  ma_heatT = 10,
  dr_empiricalNull = FALSE,
  dr_direction = TRUE,
  dr_directionT = 5,
  dr_directionRegressLibSize = FALSE,
  nCores = 6,
  seed = 20261212
)

prefix <- file.path(outdir, paste0("scTenifoldKnk_", target_gene))
fwrite(
  as.data.table(output$diffRegulation),
  file = paste0(prefix, "_diffRegulation.tsv"),
  sep = "\t"
)
fwrite(
  as.data.table(output$manifoldAlignment, keep.rownames = "gene"),
  file = paste0(prefix, "_manifoldAlignment.tsv"),
  sep = "\t"
)
saveRDS(output, file = paste0(prefix, "_full.rds"), compress = "xz")

elapsed_minutes <- as.numeric(
  difftime(Sys.time(), start_time, units = "mins")
)
manifest <- data.table(
  gene = target_gene,
  input_genes = nrow(counts),
  input_cells = ncol(counts),
  networks = 10,
  cells_per_network = 500,
  tensor_rank = 3,
  n_cores = 6,
  seed = 20261212,
  elapsed_minutes = elapsed_minutes,
  significant_genes_fdr_0_05 = sum(
    output$diffRegulation$p.adj < 0.05,
    na.rm = TRUE
  )
)
fwrite(
  manifest,
  file = paste0(prefix, "_run_manifest.tsv"),
  sep = "\t"
)
print(manifest)
