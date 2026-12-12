#!/usr/bin/env Rscript
# Draw targeted strengthening figures from generated result tables.

suppressPackageStartupMessages({
  library(ggplot2)
  library(gridExtra)
  library(data.table)
})

outdir <- file.path("outputs", "strengthening", "figures")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
knockout_dir <- file.path("outputs", "strengthening", "virtual_knockout")

knockouts <- c("MTHFD2", "ME2", "RBM47", "KRT19", "PA2G4")
genes <- c("COX5B", "BTG1", "HLA-E", "PNRC1", "PABPC1", "TMEM66")
rows <- list()
for (knockout in knockouts) {
  frame <- fread(
    file.path(
      knockout_dir,
      sprintf("scTenifoldKnk_%s_diffRegulation.tsv", knockout)
    )
  )
  subset <- frame[match(genes, frame$gene)]
  rows[[knockout]] <- data.table(
    knockout = knockout,
    downstream_gene = subset$gene,
    Z = subset$Z,
    FDR = subset$p.adj,
    direction = subset$direction
  )
}
heat <- rbindlist(rows)
heat[, knockout := factor(knockout, levels = knockouts)]
heat[, downstream_gene := factor(downstream_gene, levels = rev(genes))]
heat[, role := ifelse(knockout %in% c("MTHFD2", "ME2"), "Candidate", "Control")]
heat[, label := ifelse(FDR < 0.05, "*", "")]

p_heat <- ggplot(heat, aes(x = knockout, y = downstream_gene, fill = Z)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = label), vjust = 0.72, size = 5) +
  scale_fill_gradient2(
    low = "#2166AC",
    mid = "white",
    high = "#B2182B",
    midpoint = 0
  ) +
  labs(
    title = "A  Virtual knockout downstream effects",
    subtitle = "Network alignment Z-score; * FDR < 0.05",
    x = NULL,
    y = NULL
  ) +
  theme_minimal(base_size = 11) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(angle = 30, hjust = 1)
  )

overview <- fread(file.path(knockout_dir, "virtual_knockout_overview.tsv"))
overview[, knockout := factor(knockout, levels = knockouts)]
overview[, candidate := knockout %in% c("MTHFD2", "ME2")]
p_counts <- ggplot(
  overview,
  aes(x = knockout, y = significant_genes_fdr_0_05, fill = candidate)
) +
  geom_col(width = 0.7) +
  geom_text(aes(label = significant_genes_fdr_0_05), vjust = -0.4) +
  scale_fill_manual(values = c(`TRUE` = "#B2182B", `FALSE` = "#777777")) +
  labs(
    title = "B  Number of significantly perturbed genes",
    subtitle = "Candidate effects are not more numerous than negative controls",
    x = NULL,
    y = "Genes with FDR < 0.05"
  ) +
  ylim(0, max(overview$significant_genes_fdr_0_05) * 1.2) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "none")

png(
  file.path(outdir, "Figure18_virtual_knockout.png"),
  width = 11,
  height = 8,
  units = "in",
  res = 300
)
grid.arrange(p_heat, p_counts, heights = c(2.1, 1))
dev.off()

hits <- fread(file.path("outputs", "strengthening", "L1000CDS2_hits_long.tsv"))
primary <- hits[signature %in% c("UC_meta_top150", "UC_meta_top75")]
primary[, compound_key := ifelse(
  pubchem_id != "",
  pubchem_id,
  pert_id
)]
drugs <- primary[
  ,
  .(
    compound = names(sort(table(pert_desc), decreasing = TRUE))[1],
    max_score = max(score),
    gut_hit = any(cell_id %in% c("HT29", "HCT116", "CACO2", "SW480", "COLO205")),
    signatures = uniqueN(signature)
  ),
  by = .(compound_key)
][order(-max_score, -signatures, -gut_hit)][1:15]
drugs[, compound := factor(compound, levels = rev(compound))]
p_drug <- ggplot(
  drugs,
  aes(x = compound, y = max_score, fill = gut_hit)
) +
  geom_col(width = 0.75) +
  coord_flip() +
  scale_fill_manual(
    values = c(`FALSE` = "#9E9E9E", `TRUE` = "#C44E52"),
    labels = c("No gut-line hit", "Hit in HT29/HCT116"),
    name = NULL
  ) +
  labs(
    title = "A  Primary UC meta-signature reversal",
    subtitle = "Top drugs from 75- and 150-gene signatures",
    x = NULL,
    y = "Maximum reversal score"
  ) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "bottom")

negative <- fread(file.path(
  "outputs",
  "strengthening",
  "L1000CDS2_negative_controls.tsv"
))
score_compare <- rbind(
  data.table(
    set = "Random 150/150",
    max_score = negative$max_score
  ),
  data.table(
    set = "UC meta top150",
    max_score = max(hits[signature == "UC_meta_top150", score])
  ),
  data.table(
    set = "UC meta top75",
    max_score = max(hits[signature == "UC_meta_top75", score])
  )
)
score_compare[, set := factor(
  set,
  levels = c("Random 150/150", "UC meta top150", "UC meta top75")
)]
p_null <- ggplot(score_compare, aes(x = set, y = max_score, color = set)) +
  geom_jitter(width = 0.08, size = 2.4, alpha = 0.8) +
  stat_summary(
    fun = median,
    geom = "crossbar",
    width = 0.45,
    linewidth = 0.5
  ) +
  scale_color_manual(
    values = c(
      "Random 150/150" = "#777777",
      "UC meta top150" = "#C44E52",
      "UC meta top75" = "#4C72B0"
    )
  ) +
  labs(
    title = "B  Specificity against random signatures",
    subtitle = "UC maxima exceed all 10 random controls",
    x = NULL,
    y = "Maximum reversal score"
  ) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "none")

png(
  file.path(outdir, "Figure19_L1000CDS2_drug_reversal.png"),
  width = 12,
  height = 8,
  units = "in",
  res = 300
)
grid.arrange(p_drug, p_null, widths = c(1.35, 1))
dev.off()

docking <- fread(file.path(
  "outputs",
  "strengthening",
  "docking",
  "vina_docking_results.tsv"
))
docking <- docking[!is.na(vina_affinity_kcal_mol)]
top_docking <- docking[
  order(target, vina_affinity_kcal_mol),
  head(.SD, 12),
  by = target
]
top_docking[, label := fifelse(
  source == "PDB positive control",
  paste0(name, " (co-crystal)"),
  name
)]
top_docking[, label := factor(
  label,
  levels = unique(label[order(target, -vina_affinity_kcal_mol)])
)]
p_dock <- ggplot(
  top_docking,
  aes(x = label, y = vina_affinity_kcal_mol, fill = source)
) +
  geom_col(width = 0.75) +
  coord_flip() +
  facet_wrap(~target, scales = "free_y", ncol = 1) +
  scale_fill_manual(
    values = c(
      "ChEMBL activity" = "#4C72B0",
      "L1000CDS2 reversal" = "#C44E52",
      "PDB positive control" = "#222222"
    ),
    name = NULL
  ) +
  labs(
    title = "A  Targeted molecular docking",
    subtitle = "AutoDock Vina scores at the co-crystal-defined pocket",
    x = NULL,
    y = "Best affinity (kcal/mol)"
  ) +
  theme_minimal(base_size = 10) +
  theme(legend.position = "bottom")

paired <- dcast(
  docking[target_annotation == "MTHFD2+ME2"],
  name ~ target,
  value.var = "vina_affinity_kcal_mol"
)
paired <- paired[complete.cases(paired)]
paired[, gut_support := name %in% c(
  "PD-0325901",
  "trametinib",
  "AS-605240",
  "PD-184352",
  "PP-110"
)]
p_pairs <- ggplot(
  paired,
  aes(x = MTHFD2, y = ME2, color = gut_support)
) +
  geom_abline(slope = 1, intercept = 0, color = "grey70") +
  geom_point(size = 2.6, alpha = 0.85) +
  geom_text(
    aes(label = name),
    size = 2.7,
    vjust = -0.7,
    check_overlap = TRUE,
    show.legend = FALSE
  ) +
  scale_color_manual(
    values = c(`FALSE` = "#777777", `TRUE` = "#C44E52"),
    labels = c("No intestinal-line hit", "Intestinal-line hit"),
    name = NULL
  ) +
  labs(
    title = "B  Dual-target docking of L1000 candidates",
    x = "MTHFD2 affinity (kcal/mol)",
    y = "ME2 affinity (kcal/mol)"
  ) +
  theme_minimal(base_size = 10) +
  theme(legend.position = "bottom")

png(
  file.path(outdir, "Figure20_targeted_molecular_docking.png"),
  width = 13,
  height = 9,
  units = "in",
  res = 300
)
grid.arrange(p_dock, p_pairs, widths = c(1.45, 1))
dev.off()
