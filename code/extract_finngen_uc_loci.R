#!/usr/bin/env Rscript
# Extract only the two candidate-gene loci from FinnGen R12 UC GWAS.

suppressPackageStartupMessages(library(Rsamtools))

outdir <- file.path("data", "external_strengthening", "gwas_catalog", "finngen")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

gwas_url <- paste0(
  "https://storage.googleapis.com/finngen-public-data-r12/",
  "summary_stats/release/finngen_R12_K11_UC_STRICT2.gz"
)
index_url <- paste0(gwas_url, ".tbi")
regions <- list(
  MTHFD2 = list(
    chromosome = "2",
    start = 73186172L,
    end = 75218432L
  ),
  ME2 = list(
    chromosome = "18",
    start = 49878664L,
    end = 51954257L
  )
)

column_names <- c(
  "chromosome",
  "position",
  "ref",
  "alt",
  "rsids",
  "nearest_genes",
  "p_value",
  "neg_log10_p",
  "beta",
  "se",
  "alt_af",
  "alt_af_cases",
  "alt_af_controls"
)

tabix_file <- TabixFile(gwas_url, index = index_url)
manifest <- list()
for (gene in names(regions)) {
  region <- regions[[gene]]
  query <- GRanges(
    seqnames = region$chromosome,
    ranges = IRanges(start = region$start, end = region$end)
  )
  records <- scanTabix(tabix_file, param = query)
  lines <- unlist(records, use.names = FALSE)
  if (length(lines) == 0) {
    stop(sprintf("No FinnGen variants returned for %s", gene))
  }
  frame <- read.delim(
    text = paste(lines, collapse = "\n"),
    header = FALSE,
    sep = "\t",
    quote = "",
    comment.char = "",
    col.names = column_names,
    stringsAsFactors = FALSE
  )
  frame$candidate_gene <- gene
  output <- file.path(outdir, sprintf("FinnGen_R12_UC_%s_locus.tsv", gene))
  write.table(
    frame,
    file = output,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )
  manifest[[gene]] <- list(
    gene = gene,
    chromosome = region$chromosome,
    start = region$start,
    end = region$end,
    variants = nrow(frame),
    min_p = min(frame$p_value),
    lead_variant = frame$position[which.min(frame$p_value)],
    lead_rsid = frame$rsids[which.min(frame$p_value)],
    output = output,
    source_url = gwas_url,
    index_url = index_url
  )
  message(
    sprintf(
      "%s: %d variants; min p=%.4g",
      gene,
      nrow(frame),
      min(frame$p_value)
    )
  )
}

metadata_url <- "https://r12.finngen.fi/api/pheno/K11_UC_STRICT2"
metadata <- readLines(metadata_url, warn = FALSE)
writeLines(
  metadata,
  con = file.path(outdir, "FinnGen_R12_UC_phenotype.json")
)
writeLines(
  jsonlite::toJSON(manifest, auto_unbox = TRUE, pretty = TRUE),
  con = file.path(outdir, "FinnGen_R12_UC_locus_manifest.json")
)
