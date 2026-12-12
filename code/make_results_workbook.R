#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(writexl))

read_tsv <- function(path, bom = FALSE) {
  read.delim(
    path,
    check.names = FALSE,
    fileEncoding = if (bom) "UTF-8-BOM" else "UTF-8"
  )
}

single_cell_suffix <- if (
  file.exists("outputs/single_cell/GSE125527_target_celltype_tests.tsv") &&
  file.exists("outputs/single_cell/GSE116222_sample_pseudobulk.tsv")
) "" else "_prefix"

sheets <- list(
  "00_README" = data.frame(
    Item = c(
      "Project",
      "Generated",
      "Scope",
      "Interpretation"
    ),
    Value = c(
      "UC mitochondrial senescence multi-cohort study",
      "2026-12-12",
      "Bulk discovery, candidate space, stability, external validation, model component ablation, tissue state, infliximab response, immune composition, single-cell localization, eQTL annotation, functional enrichment",
      "Candidate transferability and cellular context; not a validated clinical biomarker"
    )
  ),
  "01_Sample_Selection" = read_tsv(
    "outputs/sample_selection/sample_selection_summary.tsv",
    bom = TRUE
  ),
  "02_Discovery_Summary" = read_tsv(
    "outputs/discovery/meta_summary.tsv"
  ),
  "03_MSR_Candidates" = read_tsv(
    "outputs/candidate_space/candidate_genes_with_meta.tsv",
    bom = TRUE
  ),
  "04_MSR_Cohort_Effects" = read_tsv(
    "outputs/discovery/MSR_DEG_cohort_effects.tsv",
    bom = TRUE
  ),
  "05_Stability_Frequency" = read_tsv(
    "outputs/stability/stability_selection.tsv"
  ),
  "06_Stability_Limits" = read_tsv(
    "outputs/stability/stability_limit_sensitivity.tsv",
    bom = TRUE
  ),
  "07_Internal_Validation" = read_tsv(
    "outputs/internal_validation/bootstrap_optimism.tsv"
  ),
  "08_Leave_One_Cohort_Out" = read_tsv(
    "outputs/internal_validation/leave_one_cohort_out.tsv"
  ),
  "09_External_Validation" = read_tsv(
    "outputs/model_validation/external_validation_metrics_all.tsv",
    bom = TRUE
  ),
  "10_Tissue_State" = read_tsv(
    "outputs/tissue_state/tissue_state_summary.tsv"
  ),
  "11_Immune_Composition" = read_tsv(
    "outputs/single_cell/GSE125527_composition_tests.tsv"
  ),
  "12_Immune_MTHFD2" = read_tsv(
    paste0(
      "outputs/single_cell/GSE125527_target_celltype_tests",
      single_cell_suffix,
      ".tsv"
    )
  ),
  "13_Immune_ME2_Axis" = read_tsv(
    paste0(
      "outputs/single_cell/GSE125527_axis_tests",
      single_cell_suffix,
      ".tsv"
    )
  ),
  "14_BT_Subclusters" = read_tsv(
    paste0(
      "outputs/single_cell/GSE125527_B_T_subcluster_axis_tests",
      single_cell_suffix,
      ".tsv"
    )
  ),
  "15_Epithelial_States" = read_tsv(
    paste0(
      "outputs/single_cell/GSE116222_condition_summary",
      single_cell_suffix,
      ".tsv"
    )
  ),
  "16_Model_Components" = read_tsv(
    "outputs/model_validation/model_component_comparison.tsv"
  ),
  "17_Treatment_Paired" = read_tsv(
    "outputs/treatment_response/GSE16879_paired_tests.tsv"
  ),
  "18_Treatment_Groups" = read_tsv(
    "outputs/treatment_response/GSE16879_response_group_tests.tsv"
  ),
  "19_Treatment_Response_AUC" = read_tsv(
    "outputs/treatment_response/GSE16879_baseline_response_auc.tsv"
  ),
  "20_eQTLGen_MSR_DEGs" = read_tsv(
    "outputs/eQTLGen_candidate_summary.tsv"
  ),
  "21_Integrated_Evidence" = read_tsv(
    "outputs/candidate_space/MSR_DEG_integrated_evidence.tsv"
  ),
  "22_Age_Sex_Adjustment" = read_tsv(
    "outputs/clinical_covariates/GSE38713_age_sex_adjustment.tsv"
  ),
  "23_Activity_Associations" = read_tsv(
    "outputs/clinical_covariates/GSE193677_activity_associations.tsv"
  ),
  "24_Clinician_Activity" = read_tsv(
    "outputs/clinical_covariates/GSE193677_clinician_activity_tests.tsv"
  ),
  "25_Gene_Pair_Coherence" = read_tsv(
    "outputs/coherence/MTHFD2_ME2_spearman.tsv"
  ),
  "26_GSE193_Sampling" = read_tsv(
    "outputs/gse193677_sampling/sampling_sensitivity_summary.tsv"
  ),
  "27_WithinPatient_Axis" = read_tsv(
    "outputs/gse193677_sampling/within_patient_axis_variability.tsv"
  ),
  "28_Region_Sensitivity" = read_tsv(
    "outputs/gse193677_region/region_sensitivity.tsv"
  ),
  "29_Meta_Influence" = read_tsv(
    "outputs/meta_influence/MSR_DEG_meta_influence.tsv"
  ),
  "30_Mixed_Models" = read_tsv(
    "outputs/gse193677_mixed/mixed_model_results.tsv"
  ),
  "31_GO_Enrichment" = read_tsv(
    "outputs/functional/MSR_DEG_GO_BP_enrichment_filtered.tsv"
  ),
  "32_KEGG_Enrichment" = read_tsv(
    "outputs/functional/MSR_DEG_KEGG_enrichment_filtered.tsv"
  ),
  "33_STRING_Edges" = read_tsv(
    "outputs/functional/MSR_DEG_STRING_edges.tsv"
  )
)

output <- "outputs/UC_study_results_summary.xlsx"
write_xlsx(sheets, output)
cat("Wrote:", normalizePath(output), "\n")

