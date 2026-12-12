#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(ggplot2))

dir.create("outputs/candidate_space", recursive = TRUE, showWarnings = FALSE)
dir.create("outputs/figures", recursive = TRUE, showWarnings = FALSE)

meta <- read.delim(
  "outputs/discovery/MSR_DEG_cohort_effects.tsv",
  check.names = FALSE,
  fileEncoding = "UTF-8-BOM"
)
stability <- read.delim(
  "outputs/stability/stability_selection.tsv",
  check.names = FALSE
)
eqtl <- read.delim(
  "outputs/eQTLGen_candidate_summary.tsv",
  check.names = FALSE
)
string <- read.delim(
  "outputs/functional/MSR_DEG_STRING_edges.tsv",
  check.names = FALSE
)

string_degree <- table(c(string$gene1, string$gene2))
integrated <- meta
integrated$stability_frequency <- stability$consensus_frequency[
  match(integrated$gene, stability$gene)
]
integrated$strict_stable <- stability$strict_stable[
  match(integrated$gene, stability$gene)
]
integrated$strict_stable[is.na(integrated$strict_stable)] <- FALSE
integrated$direction_consistency <- stability$direction_consistency[
  match(integrated$gene, stability$gene)
]
integrated$eqtl_significant_pairs <- eqtl$SignificantPairs[
  match(integrated$gene, eqtl$GeneSymbol)
]
integrated$eqtl_significant_pairs[is.na(integrated$eqtl_significant_pairs)] <- 0
integrated$string_degree <- as.integer(string_degree[integrated$gene])
integrated$string_degree[is.na(integrated$string_degree)] <- 0

write.table(
  integrated,
  "outputs/candidate_space/MSR_DEG_integrated_evidence.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

heat <- do.call(
  rbind,
  lapply(
    c(
      "GSE75214_logFC",
      "GSE87466_logFC",
      "GSE38713_logFC",
      "meta_logFC"
    ),
    function(column) {
      data.frame(
        gene = integrated$gene,
        effect = column,
        logFC = integrated[[column]],
        stringsAsFactors = FALSE
      )
    }
  )
)
heat$effect <- factor(
  heat$effect,
  levels = c(
    "GSE75214_logFC",
    "GSE87466_logFC",
    "GSE38713_logFC",
    "meta_logFC"
  ),
  labels = c("GSE75214", "GSE87466", "GSE38713", "Meta-analysis")
)
heat$gene <- factor(heat$gene, levels = rev(integrated$gene))

p_effect <- ggplot(heat, aes(effect, gene, fill = logFC)) +
  geom_tile(color = "white", linewidth = 0.7) +
  geom_text(aes(label = sprintf("%+.2f", logFC)), size = 3.1) +
  scale_fill_gradient2(
    low = "#3E6D8A",
    mid = "white",
    high = "#B24C57",
    midpoint = 0
  ) +
  labs(
    x = NULL,
    y = NULL,
    fill = "logFC",
    title = "A  Cross-cohort candidate effects"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(angle = 30, hjust = 1)
  )

evidence <- rbind(
  data.frame(
    gene = integrated$gene,
    evidence = "Strictly stable\nat 20 features",
    present = integrated$strict_stable
  ),
  data.frame(
    gene = integrated$gene,
    evidence = "Blood cis-eQTL",
    present = integrated$eqtl_significant_pairs > 0
  ),
  data.frame(
    gene = integrated$gene,
    evidence = "STRING edge",
    present = integrated$string_degree > 0
  )
)
evidence$gene <- factor(evidence$gene, levels = rev(integrated$gene))
evidence$evidence <- factor(
  evidence$evidence,
  levels = c(
    "Strictly stable\nat 20 features",
    "Blood cis-eQTL",
    "STRING edge"
  )
)

p_evidence <- ggplot(evidence, aes(evidence, gene)) +
  geom_point(
    aes(color = present, size = ifelse(present, 4.3, 2.3)),
    show.legend = FALSE
  ) +
  scale_color_manual(values = c(`TRUE` = "#B24C57", `FALSE` = "#D7DADD")) +
  labs(
    x = NULL,
    y = NULL,
    title = "B  Evidence layers"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    panel.grid.major = element_line(color = "grey92"),
    axis.text.x = element_text(angle = 25, hjust = 1)
  )

ggsave(
  "outputs/figures/Figure11A_candidate_effect_matrix.png",
  p_effect,
  width = 6.2,
  height = 5,
  dpi = 220
)
ggsave(
  "outputs/figures/Figure11B_candidate_evidence_layers.png",
  p_evidence,
  width = 4.2,
  height = 5,
  dpi = 220
)

print(integrated)
cat("Wrote integrated evidence table and Figure 11 panels\n")
