#!/usr/bin/env python3
"""Audit final manuscript claims against generated result tables and figures."""

from __future__ import annotations

import csv
import re
from pathlib import Path

from docx import Document
from docx.oxml.ns import qn


ROOT = Path(__file__).resolve().parents[2]
MANUSCRIPT = ROOT / "outputs" / "13_manuscript_full_draft_v3.md"
REPORT = ROOT / "outputs" / "32_final_manuscript_audit.md"


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def main() -> None:
    text = MANUSCRIPT.read_text(encoding="utf-8")
    checks: list[tuple[str, bool, str]] = []

    def require(label: str, value: str) -> None:
        checks.append((label, value in text, value))

    require(
        "Title uses immune-cell context",
        "Immune-Cell Context in Ulcerative Colitis",
    )
    require("Discovery total", "199 UC and 45 colon controls")
    require("Shared genes", "18,752 genes")
    require("FDR-positive genes", "7,559 genes")
    require("Effect-filtered genes", "3,109")
    require("MTHFD2 meta effect", "meta-logFC 1.020")
    require("MTHFD2 meta FDR", "2.26x10^-5")
    require("ME2 meta effect", "meta-logFC -0.598")
    require("ME2 meta FDR", "9.32x10^-23")
    require("Candidate universe", "contained 68 genes")
    require("Detectable candidates", "Sixty-seven were detectable")
    require("Significant candidates", "eight were MSR-DEGs")
    require("MTHFD2 stability", "92.8%")
    require("ME2 stability", "98.4%")
    require("GSE193 primary AUC", "0.738")
    require("GSE193 random AUC", "0.674")
    require("GSE179 AUC", "0.767")
    require("GSE16879 AUC", "0.986")
    require("GSE193 calibration", "0.424")
    require("GSE179 calibration", "0.576")
    require("Treatment axis P", "P=0.00719")
    require("Treatment axis FDR", "FDR=0.019")
    require("T-cell axis FDR", "FDR = 0.0528")
    require("GSE116 MTHFD2 FDR", "0.145")
    require("Age/sex-adjusted MTHFD2", "+1.829")
    require("Mayo correlation", "rho 0.310")
    require("CRP correlation", "rho 0.189")
    require("Mixed-model MTHFD2", "+0.413")
    require("Mixed-model ME2", "-0.112")
    require("GTEx candidate eQTL records", "141 significant candidate-gene eQTL records")
    require("ME2 sigmoid cis-MR", "OR 0.84, 95% CI 0.67-1.05")
    require("ME2 cross-dataset cis-MR", "OR 0.78, 0.61-1.01")
    require("MTHFD2 cis-MR", "OR 0.85, 0.62-1.16")
    require("Cis-MR table numbering", "Table 2")
    require("ME2 credible-set size", "contained 53 variants")
    require("Credible-set binomial P", "9.64x10^-7")
    require("Virtual knockout MTHFD2", "MTHFD2 affected 28 non-self genes")
    require("Virtual knockout ME2", "ME2 affected 23")
    require("L1000 150 signature score", "0.0753")
    require("L1000 75 signature score", "0.0984")
    require("L1000 empirical P", "empirical P = 0.091")
    require("MTHFD2 docking top score", "-10.91")
    require("ME2 docking top score", "-8.85")
    require("Public code URL", "https://github.com/DocJin/uc-mito-senescence-code")
    checks.append(
        (
            "No private repository URL in manuscript",
            "uc-mito-senescence-paper1" not in text,
            "private URL absent",
        )
    )
    checks.append(
        (
            "No unresolved pending markers",
            not re.search(r"\[PENDING\]|GITHUB_REPOSITORY_URL_PLACEHOLDER", text),
            "pending markers absent",
        )
    )
    checks.append(
        (
            "No orphan table numbering",
            "Table 5" not in text,
            "Table 5 absent",
        )
    )

    for number in range(1, 21):
        checks.append(
            (
                f"Figure {number} cited in body",
                f"(Figure {number})" in text,
                f"(Figure {number})",
            )
        )
        checks.append(
            (
                f"Figure {number} legend present",
                f"**Figure {number}.**" in text,
                f"**Figure {number}.**",
            )
        )

    figure_files = {
        1: "Figure1_study_design.png",
        2: "Figure2_cohort_PCA.png",
        3: "Figure3_meta_analysis.png",
        4: "Figure4_stability_selection.png",
        5: "Figure5_functional_enrichment.png",
        6: "Figure6_model_performance.png",
        7: "Figure7_tissue_state_activity.png",
        8: "Figure8_single_cell.png",
        9: "Figure9_infliximab_treatment_response.png",
        10: "Figure10_model_component_comparison.png",
        11: "Figure11_candidate_evidence_integration.png",
        12: "Figure12_clinical_context.png",
        13: "Figure13_gene_pair_coherence.png",
        14: "Figure14_GSE193677_sampling_sensitivity.png",
        15: "Figure15_GSE193677_region_sensitivity.png",
        16: "Figure16_meta_influence.png",
        17: "Figure17_GSE193677_mixed_models.png",
    }
    strengthening_figure_files = {
        18: "Figure18_virtual_knockout.png",
        19: "Figure19_L1000CDS2_drug_reversal.png",
        20: "Figure20_targeted_molecular_docking.png",
    }
    for number, filename in figure_files.items():
        path = ROOT / "outputs" / "figures" / filename
        checks.append(
            (
                f"Figure {number} file exists",
                path.exists() and path.stat().st_size > 0,
                filename,
            )
        )
    for number, filename in strengthening_figure_files.items():
        path = ROOT / "outputs" / "strengthening" / "figures" / filename
        checks.append(
            (
                f"Figure {number} file exists",
                path.exists() and path.stat().st_size > 0,
                filename,
            )
        )

    meta = {
        row["metric"]: row["value"]
        for row in read_tsv(ROOT / "outputs" / "discovery" / "meta_summary.tsv")
    }
    checks.append(
        (
            "Discovery summary source values",
            meta.get("meta_genes") == "18752"
            and meta.get("meta_fdr_0.05") == "7559"
            and meta.get("meta_fdr_0.05_abs_logfc_0.5") == "3109",
            str(meta),
        )
    )

    external = {
        row["accession"]: row
        for row in read_tsv(
            ROOT / "outputs" / "model_validation" /
            "external_validation_metrics_all.tsv"
        )
    }
    checks.append(
        (
            "External metric source values",
            abs(float(external["GSE193677"]["auc"]) - 0.7383812657771367) < 1e-12
            and abs(float(external["GSE179285"]["auc"]) - 0.767441860465116) < 1e-12
            and abs(float(external["GSE16879"]["auc"]) - 0.986111111111111) < 1e-12,
            "external AUCs",
        )
    )

    sampling = {
        row["analysis"]: row
        for row in read_tsv(
            ROOT / "outputs" / "gse193677_sampling" /
            "sampling_sensitivity_summary.tsv"
        )
    }
    checks.append(
        (
            "Sampling sensitivity source values",
            abs(
                float(sampling["Random one biopsy, median"]["auc"]) - 0.674291
            ) < 1e-5
            and abs(
                float(sampling["Mean of all colon biopsies per participant"]["auc"])
                - 0.672681
            ) < 1e-5,
            "random and mean AUC",
        )
    )

    mixed = read_tsv(
        ROOT / "outputs" / "gse193677_mixed" / "mixed_model_results.tsv"
    )
    adjusted = {
        row["metric"]: row
        for row in mixed
        if row["model"] == "Patient random intercept + region + age + sex"
    }
    checks.append(
        (
            "Mixed-model source values",
            abs(float(adjusted["MTHFD2_log2_cpm"]["estimate"]) - 0.412973) < 1e-5
            and abs(float(adjusted["ME2_log2_cpm"]["estimate"]) + 0.111522) < 1e-5,
            "adjusted MTHFD2 and ME2",
        )
    )
    mr = {
        (row["gene"], row["tissue"], row["instrument_rsid"]): row
        for row in read_tsv(
            ROOT / "outputs" / "strengthening" /
            "cis_MR_summary_with_OR.tsv"
        )
    }
    checks.append(
        (
            "Cis-MR summary source values",
            abs(
                float(
                    mr[("ME2", "Colon_Transverse", "rs2040292")][
                        "odds_ratio_per_sd_expression"
                    ]
                )
                - 0.6411063652338195
            )
            < 1e-12
            and abs(
                float(
                    mr[("ME2", "Colon_Sigmoid", "rs2427777")][
                        "odds_ratio_per_sd_expression"
                    ]
                )
                - 0.7810633053910703
            )
            < 1e-12,
            "cis-MR odds ratios",
        )
    )
    virtual = {
        row["knockout"]: row
        for row in read_tsv(
            ROOT / "outputs" / "strengthening" / "virtual_knockout" /
            "virtual_knockout_overview.tsv"
        )
    }
    checks.append(
        (
            "Virtual knockout source values",
            virtual["MTHFD2"]["significant_genes_fdr_0_05"] == "28"
            and virtual["ME2"]["significant_genes_fdr_0_05"] == "23"
            and virtual["PA2G4"]["significant_genes_fdr_0_05"] == "32",
            "MTHFD2/ME2/PA2G4 counts",
        )
    )
    docking = read_tsv(
        ROOT / "outputs" / "strengthening" / "docking" /
        "vina_docking_results.tsv"
    )
    docking_values = {
        (row["target"], row["source_id"]): row["vina_affinity_kcal_mol"]
        for row in docking
    }
    checks.append(
        (
            "Docking source values",
            abs(float(docking_values[("MTHFD2", "49836027")]) + 10.91) < 1e-9
            and abs(float(docking_values[("ME2", "CHEMBL5653589")]) + 8.854)
            < 1e-9,
            "top docking affinities",
        )
    )

    docx_path = (
        ROOT
        / "outputs"
        / "manuscript"
        / "UC_mitochondrial_senescence_manuscript.docx"
    )
    document = Document(docx_path)
    docx_text = "\n".join(
        node.text or "" for node in document.element.body.iter(qn("w:t"))
    )
    checks.extend(
        [
            (
                "Word title updated",
                "Immune-Cell Context" in document.core_properties.title
                and "Immune Cell Remodeling" not in document.core_properties.title,
                document.core_properties.title or "",
            ),
            (
                "Word contains 20 figures",
                len(document.inline_shapes) == 20,
                str(len(document.inline_shapes)),
            ),
            (
                "Word contains public code URL",
                "https://github.com/DocJin/uc-mito-senescence-code" in docx_text,
                "public code URL",
            ),
            (
                "Word excludes private repository URL",
                "https://github.com/DocJin/uc-mito-senescence-paper1"
                not in docx_text,
                "private URL absent",
            ),
            (
                "Word has no URL placeholder",
                "GITHUB_REPOSITORY_URL_PLACEHOLDER" not in docx_text,
                "placeholder absent",
            ),
        ]
    )

    failures = [item for item in checks if not item[1]]
    lines = [
        "# Final Manuscript Audit",
        "",
        f"Date: 2026-12-12",
        "",
        f"Checks run: {len(checks)}",
        f"Passed: {len(checks) - len(failures)}",
        f"Failed: {len(failures)}",
        "",
    ]
    if failures:
        lines.append("## Failures")
        lines.append("")
        for label, _, expected in failures:
            lines.append(f"- **{label}**: expected `{expected}`")
    else:
        lines.append(
            "All manuscript numerical checks, figure citations, legend entries, "
            "figure assets, title, code URL, and source-table consistency checks passed."
        )
    REPORT.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"Wrote: {REPORT}")
    print(f"Checks: {len(checks)}, failures: {len(failures)}")
    if failures:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
