#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) {
  stop(
    "Usage: build_candidate_space.R ",
    "<annotation-dir> <meta-results> <outdir>"
  )
}

annotation_dir <- normalizePath(args[[1L]], mustWork = TRUE)
meta_file <- normalizePath(args[[2L]], mustWork = TRUE)
outdir <- args[[3L]]
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
outdir <- normalizePath(outdir, mustWork = TRUE)
original_wd <- getwd()
setwd(annotation_dir)
on.exit(setwd(original_wd), add = TRUE)

suppressPackageStartupMessages(library(readxl))
suppressPackageStartupMessages(library(rtracklayer))

mito <- read_excel(
  file.path(annotation_dir, "Human.MitoCarta3.0.xls"),
  sheet = "A Human MitoCarta3.0"
)
mito_genes <- unique(toupper(trimws(mito[["Symbol"]])))
mito_genes <- mito_genes[!is.na(mito_genes) & nzchar(mito_genes)]

if (
  file.exists("CellAge.bb") &&
    file.exists("GenAge.bb")
) {
  cellage_genes <- toupper(trimws(
    mcols(import("CellAge.bb", format = "bigBed"))[["name"]]
  ))
  genage_genes <- toupper(trimws(
    mcols(import("GenAge.bb", format = "bigBed"))[["name"]]
  ))
} else {
  genage <- read.delim(
    file.path(annotation_dir, "GenAge_humanAgeingGenes.tsv"),
    header = FALSE,
    stringsAsFactors = FALSE
  )
  genage_genes <- unique(toupper(trimws(genage[[1L]])))

  cellage <- read_excel(
    file.path(annotation_dir, "CellAge_Additional_File_1.xlsx"),
    sheet = "Table S5",
    skip = 1
  )
  cellage_genes <- unique(toupper(trimws(cellage[["Gene name"]])))
}
genage_genes <- unique(genage_genes[!is.na(genage_genes) & nzchar(genage_genes)])
cellage_genes <- unique(cellage_genes[!is.na(cellage_genes) & nzchar(cellage_genes)])

hagr_genes <- unique(c(genage_genes, cellage_genes))
candidate_genes <- sort(intersect(mito_genes, hagr_genes))

candidate_table <- data.frame(
  gene = candidate_genes,
  in_mitocarta = TRUE,
  in_hagr = TRUE,
  in_genage = candidate_genes %in% genage_genes,
  in_cellage = candidate_genes %in% cellage_genes,
  stringsAsFactors = FALSE
)

meta <- read.delim(meta_file, stringsAsFactors = FALSE)
meta <- meta[match(candidate_genes, meta$gene), , drop = FALSE]
meta$gene <- NULL
meta$detected_in_meta = !is.na(meta$meta_logFC)
meta$metadeg = meta$detected_in_meta &
  meta$fdr < 0.05 &
  abs(meta$meta_logFC) > 0.5

candidate_table <- cbind(candidate_table, meta)

write.table(
  candidate_table,
  file = file.path(outdir, "candidate_genes_with_meta.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

summary <- data.frame(
  metric = c(
    "mitocarta_genes",
    "genage_human_genes",
    "cellage_genes",
    "hagr_union_genes",
    "mitocarta_hagr_overlap",
    "detected_in_three_cohort_meta",
    "significant_msr_degs"
  ),
  value = c(
    length(mito_genes),
    length(genage_genes),
    length(cellage_genes),
    length(hagr_genes),
    length(candidate_genes),
    sum(candidate_table$detected_in_meta, na.rm = TRUE),
    sum(candidate_table$metadeg, na.rm = TRUE)
  )
)
write.table(
  summary,
  file = file.path(outdir, "candidate_space_summary.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

print(summary)
cat("Candidate genes:", head(candidate_genes, 30), "\n")
