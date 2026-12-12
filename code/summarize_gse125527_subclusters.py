#!/usr/bin/env python3
"""Summarize target-gene expression by GSE125527 B/T subcluster."""

from __future__ import annotations

import csv
import gzip
import itertools
import math
from collections import Counter, defaultdict
from pathlib import Path


SUPPL = Path("data/geo/suppl")
OUTDIR = Path("outputs/single_cell")


def read_clusters(path: Path) -> dict[str, str]:
    with gzip.open(path, "rt", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        return {row["cell_id"]: row["Cluster_id"] for row in reader}


def bh_adjust(p_values: list[float]) -> list[float]:
    n = len(p_values)
    order = sorted(range(n), key=lambda index: p_values[index])
    adjusted = [0.0] * n
    running = 1.0
    for backward_rank, original_index in enumerate(reversed(order), start=1):
        rank = n - backward_rank + 1
        running = min(running, p_values[original_index] * n / rank)
        adjusted[original_index] = running
    return adjusted


def exact_p(case_values: list[float], control_values: list[float]) -> float:
    values = case_values + control_values
    n_case = len(case_values)
    observed = sum(case_values) / n_case - sum(control_values) / len(control_values)
    total = extreme = 0
    for selected_tuple in itertools.combinations(range(len(values)), n_case):
        selected = set(selected_tuple)
        case_mean = sum(values[index] for index in selected) / n_case
        control_mean = sum(
            values[index]
            for index in range(len(values))
            if index not in selected
        ) / (len(values) - n_case)
        total += 1
        extreme += abs(case_mean - control_mean) >= abs(observed) - 1e-12
    return extreme / total


def main() -> None:
    complete = OUTDIR / "GSE125527_cell_target_expression.tsv.gz"
    prefix = OUTDIR / "GSE125527_cell_target_expression_prefix.tsv.gz"
    expression_path = complete if complete.exists() else prefix
    output_suffix = "_prefix" if expression_path == prefix else ""
    print(f"Input: {expression_path}")

    cluster_map = {}
    cluster_map.update(read_clusters(SUPPL / "GSE125527_Bcell_cluster.csv.gz"))
    cluster_map.update(read_clusters(SUPPL / "GSE125527_Tcell_cluster.csv.gz"))

    cell_groups: dict[tuple[str, str], list[dict[str, float]]] = defaultdict(list)
    with gzip.open(expression_path, "rt", encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row["tissue"] != "R" or row["cell_id"] not in cluster_map:
                continue
            axis = float(row["MTHFD2_cp10k_log1p"]) - float(row["ME2_cp10k_log1p"])
            cell_groups[(cluster_map[row["cell_id"]], row["disease"])].append(
                {
                    "MTHFD2": float(row["MTHFD2_cp10k_log1p"]),
                    "ME2": float(row["ME2_cp10k_log1p"]),
                    "axis": axis,
                    "patient": row["patient"],
                }
            )

    summary_rows = []
    for (cluster, disease), rows in sorted(cell_groups.items()):
        n = len(rows)
        summary_rows.append(
            {
                "cluster_id": cluster,
                "disease": disease,
                "cells": n,
                "patients": len({row["patient"] for row in rows}),
                "MTHFD2_mean": sum(row["MTHFD2"] for row in rows) / n,
                "MTHFD2_percent_positive": sum(row["MTHFD2"] > 0 for row in rows)
                / n,
                "ME2_mean": sum(row["ME2"] for row in rows) / n,
                "ME2_percent_positive": sum(row["ME2"] > 0 for row in rows) / n,
                "axis_mean": sum(row["axis"] for row in rows) / n,
            }
        )

    summary_path = OUTDIR / (
        f"GSE125527_B_T_subcluster_summary{output_suffix}.tsv"
    )
    with summary_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(summary_rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(summary_rows)

    test_rows = []
    clusters = sorted({cluster for cluster, _ in cell_groups})
    for cluster in clusters:
        patient_values: dict[tuple[str, str], list[float]] = defaultdict(list)
        for disease in ("healthy", "diseased"):
            for row in cell_groups.get((cluster, disease), []):
                patient_values[(row["patient"], disease)].append(row["axis"])
        case = [
            sum(values) / len(values)
            for (patient, disease), values in patient_values.items()
            if disease == "diseased"
        ]
        control = [
            sum(values) / len(values)
            for (patient, disease), values in patient_values.items()
            if disease == "healthy"
        ]
        if len(case) < 2 or len(control) < 2:
            continue
        test_rows.append(
            {
                "cluster_id": cluster,
                "case_participants": len(case),
                "control_participants": len(control),
                "case_mean_axis": sum(case) / len(case),
                "control_mean_axis": sum(control) / len(control),
                "difference": sum(case) / len(case) - sum(control) / len(control),
                "exact_permutation_p": exact_p(case, control),
            }
        )
    adjusted = bh_adjust([row["exact_permutation_p"] for row in test_rows])
    for row, value in zip(test_rows, adjusted):
        row["bh_fdr"] = value
    tests_path = OUTDIR / (
        f"GSE125527_B_T_subcluster_axis_tests{output_suffix}.tsv"
    )
    with tests_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(test_rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(test_rows)

    print(f"Clusters: {len(clusters)}")
    print(f"Wrote: {summary_path}")
    print(f"Wrote: {tests_path}")


if __name__ == "__main__":
    main()
