#!/usr/bin/env python3
"""Create a compact, auditable summary of the single-cell analyses."""

from __future__ import annotations

import csv
import gzip
from collections import Counter
from pathlib import Path


OUTDIR = Path("outputs/single_cell")
REPORT = Path("outputs/16_single_cell_results_v1.md")


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def main() -> None:
    complete = (
        (OUTDIR / "GSE125527_target_celltype_tests.tsv").exists()
        and (OUTDIR / "GSE116222_sample_pseudobulk.tsv").exists()
    )
    suffix = "" if complete else "_prefix"
    status = (
        "Complete-matrix analysis."
        if complete
        else "Preliminary prefix analysis; not for definitive manuscript claims."
    )

    target_tests = read_tsv(
        OUTDIR / f"GSE125527_target_celltype_tests{suffix}.tsv"
    )
    axis_tests = read_tsv(OUTDIR / f"GSE125527_axis_tests{suffix}.tsv")
    counts_path = OUTDIR / f"GSE125527_rectal_celltype_counts{suffix}.tsv"
    if counts_path.exists():
        counts = read_tsv(counts_path)
    else:
        expression_path = (
            OUTDIR / f"GSE125527_cell_target_expression{suffix}.tsv.gz"
        )
        with gzip.open(
            expression_path,
            "rt",
            encoding="utf-8",
            newline="",
        ) as handle:
            expression_rows = csv.DictReader(handle, delimiter="\t")
            counts = []
            for row in expression_rows:
                if row["tissue"] != "R":
                    continue
                counts.append(
                    {
                        "disease": row["disease"],
                        "cell_type": row["cell_type"],
                        "patient": row["patient"],
                        "cells": "1",
                    }
                )
    subclusters = read_tsv(
        OUTDIR / f"GSE125527_B_T_subcluster_axis_tests{suffix}.tsv"
    )
    epithelial = read_tsv(
        OUTDIR / f"GSE116222_condition_summary{suffix}.tsv"
    )

    count_summary: Counter[tuple[str, str]] = Counter()
    patient_sets: dict[tuple[str, str], set[str]] = {}
    for row in counts:
        key = (row["disease"], row["cell_type"])
        count_summary[key] += int(row["cells"])
        patient_sets.setdefault(key, set()).add(row["patient"])

    lines = [
        "# Single-cell Results v1",
        "",
        "Date: 2026-12-12",
        "",
        f"Status: {status}",
        "",
        "## 1. GSE125527 rectal immune-cell coverage",
        "",
        "| Disease | Cell type | Donors | Cells |",
        "|---|---|---:|---:|",
    ]
    for (disease, cell_type), number in sorted(count_summary.items()):
        lines.append(
            f"| {disease} | {cell_type} | "
            f"{len(patient_sets[(disease, cell_type)])} | {number:,} |"
        )

    lines.extend(
        [
            "",
            "## 2. MTHFD2 and ME2 by immune cell type",
            "",
            "| Gene | Cell type | Control mean | UC mean | Difference | BH FDR |",
            "|---|---|---:|---:|---:|---:|",
        ]
    )
    selected = [
        row
        for row in target_tests
        if row["gene"] in {"MTHFD2", "ME2"}
    ]
    for row in sorted(selected, key=lambda item: (item["gene"], item["cell_type"])):
        lines.append(
            f"| {row['gene']} | {row['cell_type']} | "
            f"{float(row['control_mean']):.3f} | "
            f"{float(row['case_mean']):.3f} | "
            f"{float(row['difference']):+.3f} | "
            f"{float(row['bh_fdr']):.3g} |"
        )

    lines.extend(
        [
            "",
            "## 3. MTHFD2-ME2 axis by immune cell type",
            "",
            "| Cell type | UC - control | Exact P | BH FDR |",
            "|---|---:|---:|---:|",
        ]
    )
    for row in sorted(
        axis_tests,
        key=lambda item: float(item["mean_difference"]),
        reverse=True,
    ):
        lines.append(
            f"| {row['cell_type']} | "
            f"{float(row['mean_difference']):+.3f} | "
            f"{float(row['exact_permutation_p']):.4g} | "
            f"{float(row['bh_fdr']):.4g} |"
        )

    significant_subclusters = [
        row for row in subclusters if float(row["bh_fdr"]) < 0.05
    ]
    strongest_subcluster = min(
        subclusters,
        key=lambda item: float(item["exact_permutation_p"]),
    )
    lines.extend(
        [
            "",
            "## 4. B/T subclusters",
            "",
            f"- Clusters tested: {len(subclusters)}.",
            f"- Clusters with BH FDR < 0.05: {len(significant_subclusters)}.",
            "- Strongest nominal cluster: "
            f"{strongest_subcluster['cluster_id']} "
            f"(difference {float(strongest_subcluster['difference']):+.3f}; "
            f"P = {float(strongest_subcluster['exact_permutation_p']):.4g}; "
            f"FDR = {float(strongest_subcluster['bh_fdr']):.4g}).",
        ]
    )

    lines.extend(
        [
            "",
            "## 5. GSE116222 epithelial states",
            "",
            "| Metric | Healthy | UC non-inflamed | UC inflamed | Ordered experiments | Friedman P | BH FDR |",
            "|---|---:|---:|---:|---:|---:|---:|",
        ]
    )
    for metric in ("MTHFD2", "ME2", "axis"):
        row = next((item for item in epithelial if item["metric"] == metric), None)
        if row is None:
            continue
        lines.append(
            f"| {metric} | {float(row['healthy_mean']):.3f} | "
            f"{float(row['uc_non_inflamed_mean']):.3f} | "
            f"{float(row['uc_inflamed_mean']):.3f} | "
            f"{row['ordered_experiments']}/{row['experiments']} | "
            f"{float(row['friedman_p']):.4g} | "
            f"{float(row['friedman_bh']):.4g} |"
        )

    lines.extend(
        [
            "",
            "## 6. Interpretation boundaries",
            "",
            "- GSE125527 is CD45+ immune-enriched and does not estimate whole-tissue proportions.",
            "- GSE116222 contains epithelial libraries from three matched experiments.",
            "- Single-cell tests are donor-level or experiment-level and require independent confirmation.",
            "- Cell-type localization is biological context, not evidence of causal regulation.",
            "",
            "## 7. Primary outputs",
            "",
            f"- `outputs/single_cell/GSE125527_target_celltype_tests{suffix}.tsv`",
            f"- `outputs/single_cell/GSE125527_axis_tests{suffix}.tsv`",
            f"- `outputs/single_cell/GSE125527_B_T_subcluster_axis_tests{suffix}.tsv`",
            f"- `outputs/single_cell/GSE116222_condition_summary{suffix}.tsv`",
            "- `outputs/figures/Figure8_single_cell.png` when complete",
        ]
    )

    REPORT.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"Wrote: {REPORT}")


if __name__ == "__main__":
    main()
