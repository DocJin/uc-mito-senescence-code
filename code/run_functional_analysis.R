#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4L) {
  stop(
    "Usage: run_functional_analysis.R ",
    "<meta-results> <candidate-file> <annotation-dir> <outdir>"
  )
}

meta_file <- normalizePath(args[[1L]], mustWork = TRUE)
candidate_file <- normalizePath(args[[2L]], mustWork = TRUE)
annotation_dir <- normalizePath(args[[3L]], mustWork = TRUE)
outdir <- args[[4L]]
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

suppressPackageStartupMessages(library(ggplot2))
suppressPackageStartupMessages(library(data.table))

meta <- read.delim(meta_file, check.names = FALSE)
universe <- unique(toupper(trimws(meta$gene)))
universe <- universe[nzchar(universe)]

candidate <- read.delim(candidate_file, check.names = FALSE)
msr_genes <- unique(toupper(candidate$gene[candidate$metadeg == TRUE]))

stability_file <- file.path(
  "outputs",
  "stability",
  "stability_selection.tsv"
)
stable_genes <- character()
if (file.exists(stability_file)) {
  stability <- read.delim(stability_file, check.names = FALSE)
  stable_genes <- stability$gene[stability$strict_stable == TRUE]
}

parse_obo <- function(path) {
  lines <- readLines(path, warn = FALSE)
  blocks <- split(lines, cumsum(lines == "[Term]"))
  rows <- lapply(blocks, function(block) {
    if (!any(block == "[Term]")) return(NULL)
    get_value <- function(prefix) {
      value <- grep(paste0("^", prefix), block, value = TRUE)
      if (!length(value)) return(NA_character_)
      sub(paste0("^", prefix), "", value[[1L]])
    }
    data.frame(
      go_id = get_value("id: "),
      term = get_value("name: "),
      namespace = get_value("namespace: "),
      obsolete = !is.na(get_value("is_obsolete: ")),
      stringsAsFactors = FALSE
    )
  })
  rows <- do.call(rbind, rows)
  rows <- rows[
    !is.na(rows$go_id) &
      !rows$obsolete &
      rows$namespace == "biological_process",
    ,
    drop = FALSE
  ]
  rows
}

parse_gaf <- function(path, universe) {
  gaf <- fread(
    path,
    sep = "\t",
    header = FALSE,
    skip = "!gaf-version:",
    quote = "",
    showProgress = FALSE
  )
  gaf <- gaf[
    V9 == "P" &
      !grepl("NOT", V4, fixed = TRUE) &
      toupper(trimws(V3)) %in% universe,
    .(gene = toupper(trimws(V3)), go_id = V5)
  ]
  gaf <- unique(gaf[, .(gene, go_id)])
  mapping <- split(gaf$go_id, gaf$gene)
  list2env(mapping, envir = new.env(hash = TRUE, parent = emptyenv()))
}

run_enrichment <- function(gene_to_terms, query, universe, term_names) {
  universe <- universe[universe %in% ls(gene_to_terms)]
  query <- query[query %in% universe]
  n <- length(query)
  N <- length(universe)
  if (n == 0L || N == 0L) {
    return(data.frame(
      term_id = character(),
      term = character(),
      query_count = integer(),
      set_size = integer(),
      universe_size = integer(),
      fold_enrichment = numeric(),
      p_value = numeric(),
      genes = character(),
      fdr = numeric()
    ))
  }
  universe_terms <- unlist(mget(universe, envir = gene_to_terms), use.names = FALSE)
  query_terms <- unlist(mget(query, envir = gene_to_terms), use.names = FALSE)
  terms <- sort(unique(query_terms))
  if (length(terms) == 0L) {
    return(data.frame(
      term_id = character(),
      term = character(),
      query_count = integer(),
      set_size = integer(),
      universe_size = integer(),
      fold_enrichment = numeric(),
      p_value = numeric(),
      genes = character(),
      fdr = numeric()
    ))
  }
  q <- vapply(terms, function(term) sum(query_terms == term), integer(1))
  K <- vapply(terms, function(term) sum(universe_terms == term), integer(1))
  p <- mapply(
    function(query_count, set_size) {
      phyper(
        query_count - 1L,
        set_size,
        N - set_size,
        n,
        lower.tail = FALSE
      )
    },
    q,
    K
  )
  genes <- vapply(
    terms,
    function(term) {
      paste(
        query[vapply(query, function(gene) term %in% gene_to_terms[[gene]], logical(1))],
        collapse = ","
      )
    },
    character(1)
  )
  result <- data.frame(
    term_id = terms,
    term = ifelse(terms %in% names(term_names), term_names[terms], terms),
    query_count = q,
    set_size = K,
    universe_size = N,
    fold_enrichment = (q / n) / (K / N),
    p_value = p,
    genes = genes,
    stringsAsFactors = FALSE
  )
  result$fold_enrichment <- as.numeric(result$fold_enrichment)
  result$fdr <- p.adjust(result$p_value, method = "BH")
  result[order(result$fdr, result$p_value, -as.numeric(result$fold_enrichment)), ]
}

go_terms <- parse_obo(file.path(annotation_dir, "ontologies", "go-basic.obo"))
go_names <- setNames(go_terms$term, go_terms$go_id)
go_map <- parse_gaf(
  file.path(annotation_dir, "ontologies", "goa_human.gaf.gz"),
  universe
)
go_result <- run_enrichment(go_map, msr_genes, universe, go_names)
write.table(
  go_result,
  file = file.path(outdir, "MSR_DEG_GO_BP_enrichment.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
go_display <- go_result[
  go_result$set_size >= 10L & go_result$query_count >= 2L,
  ,
  drop = FALSE
]
write.table(
  go_display,
  file = file.path(outdir, "MSR_DEG_GO_BP_enrichment_filtered.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

kegg_genes <- read.delim(
  file.path(annotation_dir, "kegg", "hsa_gene.list"),
  header = FALSE,
  sep = "\t",
  quote = "",
  stringsAsFactors = FALSE
)
kegg_symbol <- setNames(
  sub("[;,].*$", "", kegg_genes[[4L]]),
  kegg_genes[[1L]]
)
kegg_links <- read.delim(
  file.path(annotation_dir, "kegg", "hsa_pathway_gene_links.tsv"),
  header = FALSE,
  sep = "\t",
  stringsAsFactors = FALSE
)
pathway_names <- read.delim(
  file.path(annotation_dir, "kegg", "hsa_pathway.list"),
  header = FALSE,
  sep = "\t",
  quote = "",
  stringsAsFactors = FALSE
)
pathway_name_map <- setNames(
  sub(" - Homo sapiens$", "", pathway_names[[2L]]),
  pathway_names[[1L]]
)
kegg_map <- new.env(hash = TRUE, parent = emptyenv())
for (index in seq_len(nrow(kegg_links))) {
  gene_id <- kegg_links[index, 1L]
  pathway_id <- sub("^path:", "", kegg_links[index, 2L])
  gene <- kegg_symbol[gene_id]
  if (is.na(gene) || !nzchar(gene)) next
  gene <- toupper(gene)
  if (!gene %in% universe) next
  kegg_map[[gene]] <- unique(c(kegg_map[[gene]], pathway_id))
}
kegg_result <- run_enrichment(
  kegg_map,
  msr_genes,
  universe,
  pathway_name_map
)
write.table(
  kegg_result,
  file = file.path(outdir, "MSR_DEG_KEGG_enrichment.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
kegg_display <- kegg_result[
  kegg_result$set_size >= 10L & kegg_result$query_count >= 2L,
  ,
  drop = FALSE
]
write.table(
  kegg_display,
  file = file.path(outdir, "MSR_DEG_KEGG_enrichment_filtered.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

make_enrichment_plot <- function(result, title, filename) {
  top <- head(result[result$query_count >= 1L, , drop = FALSE], 15L)
  top$term <- factor(top$term, levels = rev(unique(top$term)))
  plot <- ggplot(
    top,
    aes(-log10(fdr), term, fill = query_count)
  ) +
    geom_col(width = 0.72) +
    scale_fill_gradient(low = "#A7C7E7", high = "#B23A48") +
    labs(
      x = "-log10(BH FDR)",
      y = NULL,
      fill = "Genes",
      title = title
    ) +
    theme_classic(base_size = 11)
  ggsave(filename, plot, width = 9, height = 6, dpi = 220)
}

if (nrow(go_result)) {
  make_enrichment_plot(
    go_display,
    "MSR-DEG GO biological-process enrichment",
    file.path(outdir, "Figure5A_GO_BP_enrichment.png")
  )
}
if (nrow(kegg_result)) {
  make_enrichment_plot(
    kegg_display,
    "MSR-DEG KEGG pathway enrichment",
    file.path(outdir, "Figure5B_KEGG_enrichment.png")
  )
}

string_info <- fread(
  file.path(
    annotation_dir,
    "string",
    "9606.protein.info.v12.0.txt.gz"
  ),
  sep = "\t",
  header = TRUE,
  showProgress = FALSE
)
id_col <- names(string_info)[1L]
string_to_gene <- setNames(
  string_info$preferred_name,
  string_info[[id_col]]
)
msr_string_ids <- names(string_to_gene)[toupper(string_to_gene) %in% msr_genes]
string_links <- fread(
  file.path(
  annotation_dir,
  "string",
  "9606.protein.links.v12.0.txt.gz"
  ),
  sep = " ",
  header = TRUE,
  showProgress = FALSE
)
edge_table <- string_links[
  protein1 %in% msr_string_ids &
    protein2 %in% msr_string_ids &
    combined_score >= 400,
  .(
    gene1 = string_to_gene[protein1],
    gene2 = string_to_gene[protein2],
    combined_score
  )
]
string_edges <- as.data.frame(edge_table)
if (nrow(string_edges)) {
  string_edges <- string_edges[!duplicated(t(apply(
    string_edges[, c("gene1", "gene2")],
    1L,
    sort
  ))), ]
}
write.table(
  string_edges,
  file = file.path(outdir, "MSR_DEG_STRING_edges.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

print(head(go_result, 15))
print(head(kegg_result, 15))
print(string_edges)
cat("Wrote functional results to:", normalizePath(outdir), "\n")
