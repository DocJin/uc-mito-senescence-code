#!/usr/bin/env python3
"""Analyze donor-level rectal immune composition from GEO cell metadata."""

from __future__ import annotations

import csv
import gzip
import itertools
from collections import Counter, defaultdict
from pathlib import Path


INPUT = Path("data/geo/suppl/GSE125527_cell_metadata.csv.gz")
OUTDIR = Path("outputs/single_cell")


def bh_adjust(p_values: list[float]) -> list[float]:
    n = len(p_values)
    order = sorted(range(n), key=lambda index: p_values[index])
    adjusted = [0.0] * n
    running = 1.0
    for rank_index, original_index in enumerate(reversed(order), start=1):
        rank = n - rank_index + 1
        value = min(running, p_values[original_index] * n / rank)
        adjusted[original_index] = value
        running = value
    return adjusted


def main() -> None:
    OUTDIR.mkdir(parents=True, exist_ok=True)
    counts: dict[tuple[str, str], Counter[str]] = defaultdict(Counter)

    with gzip.open(INPUT, "rt", encoding="utf-8-sig", newline="") as handle:
        reader = csv.reader(handle)
        next(reader)
        for row in reader:
            _, _, patient, tissue, disease, cell_type = row
            if tissue != "R":
                continue
            counts[(patient, disease)][cell_type] += 1

    cell_types = sorted(
        {cell_type for group in counts.values() for cell_type in group}
    )
    patient_rows: list[dict[str, object]] = []
    for (patient, disease), group in sorted(counts.items()):
        total = sum(group.values())
        row: dict[str, object] = {
            "patient_id": patient,
            "disease": disease,
            "total_cells": total,
        }
        for cell_type in cell_types:
            row[f"{cell_type}_cells"] = group[cell_type]
            row[f"{cell_type}_proportion"] = group[cell_type] / total
        patient_rows.append(row)

    composition_file = OUTDIR / "GSE125527_rectum_patient_composition.tsv"
    with composition_file.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=list(patient_rows[0]),
            delimiter="\t",
        )
        writer.writeheader()
        writer.writerows(patient_rows)

    case_rows = [row for row in patient_rows if row["disease"] == "diseased"]
    control_rows = [row for row in patient_rows if row["disease"] == "healthy"]
    n_cases = len(case_rows)
    all_rows = case_rows + control_rows

    test_rows: list[dict[str, object]] = []
    for cell_type in cell_types:
        column = f"{cell_type}_proportion"
        observed = (
            sum(float(row[column]) for row in case_rows) / len(case_rows)
            - sum(float(row[column]) for row in control_rows) / len(control_rows)
        )
        null_differences = []
        for case_indices in itertools.combinations(range(len(all_rows)), n_cases):
            selected = set(case_indices)
            case_mean = sum(
                float(all_rows[index][column])
                for index in selected
            ) / n_cases
            control_mean = sum(
                float(all_rows[index][column])
                for index in range(len(all_rows))
                if index not in selected
            ) / (len(all_rows) - n_cases)
            null_differences.append(case_mean - control_mean)
        p_value = sum(
            abs(difference) >= abs(observed) - 1e-12
            for difference in null_differences
        ) / len(null_differences)
        test_rows.append(
            {
                "cell_type": cell_type,
                "case_mean": sum(float(row[column]) for row in case_rows)
                / len(case_rows),
                "control_mean": sum(float(row[column]) for row in control_rows)
                / len(control_rows),
                "difference": observed,
                "exact_permutation_p": p_value,
            }
        )

    adjusted = bh_adjust([float(row["exact_permutation_p"]) for row in test_rows])
    for row, value in zip(test_rows, adjusted):
        row["bh_fdr"] = value

    test_file = OUTDIR / "GSE125527_composition_tests.tsv"
    with test_file.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(test_rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(test_rows)

    print(f"Patients: UC={n_cases}, control={len(control_rows)}")
    for row in test_rows:
        print(row)


if __name__ == "__main__":
    main()
