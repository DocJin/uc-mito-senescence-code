#!/usr/bin/env python3
"""Summarize GSE116222 candidate-gene pseudobulk by epithelial state."""

from __future__ import annotations

import csv
import math
from collections import defaultdict
from pathlib import Path
from statistics import mean, median


OUTDIR = Path("outputs/single_cell")
CONDITIONS = ("Healthy", "UC_non_inflamed", "UC_inflamed")
GENES = ("MTHFD2", "ME2", "PYCR1", "CAT", "SOD2", "GPX4")


def friedman_test(
    values_by_condition: dict[str, list[float]],
) -> tuple[float, float]:
    matrix = [values_by_condition[condition] for condition in CONDITIONS]
    n = len(matrix[0])
    if any(len(values) != n for values in matrix):
        raise ValueError("Friedman input must be a complete matched block")
    rank_sums = [0.0] * len(CONDITIONS)
    tie_term = 0.0
    for row in range(n):
        paired = [(matrix[column][row], column) for column in range(len(CONDITIONS))]
        ordered = sorted(paired, key=lambda item: item[0])
        rank = 1.0
        cursor = 0
        while cursor < len(ordered):
            end = cursor + 1
            while end < len(ordered) and ordered[end][0] == ordered[cursor][0]:
                end += 1
            average_rank = (rank + (rank + end - cursor - 1)) / 2
            for _, column in ordered[cursor:end]:
                rank_sums[column] += average_rank
            tie_size = end - cursor
            tie_term += tie_size**3 - tie_size
            rank += tie_size
            cursor = end
    k = len(CONDITIONS)
    q_value = 12 / (n * k * (k + 1)) * sum(value**2 for value in rank_sums)
    q_value -= 3 * n * (k + 1)
    denominator = 1 - tie_term / (n * (k**3 - k))
    if denominator > 0:
        q_value /= denominator
    p_value = math.exp(-q_value / 2) if q_value >= 0 else 1.0
    return q_value, min(1.0, max(0.0, p_value))


def bh_adjust(p_values: list[float]) -> list[float]:
    n = len(p_values)
    order = sorted(range(n), key=lambda index: p_values[index])
    adjusted = [1.0] * n
    running = 1.0
    for backward_rank, original_index in enumerate(reversed(order), start=1):
        rank = n - backward_rank + 1
        running = min(running, p_values[original_index] * n / rank)
        adjusted[original_index] = running
    return adjusted


def main() -> None:
    complete = OUTDIR / "GSE116222_sample_pseudobulk.tsv"
    prefix = OUTDIR / "GSE116222_sample_pseudobulk_prefix.tsv"
    input_path = complete if complete.exists() else prefix
    output_suffix = "_prefix" if input_path == prefix else ""

    with input_path.open("r", encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))

    for row in rows:
        row["experiment"] = row["sample_id"][0]
        if "ME2_log1p_cp10k" in row:
            row["axis"] = (
                float(row["MTHFD2_log1p_cp10k"])
                - float(row["ME2_log1p_cp10k"])
            )

    metrics = [gene for gene in GENES if f"{gene}_log1p_cp10k" in rows[0]]
    if "axis" in rows[0]:
        metrics.append("axis")

    summary_rows = []
    for metric in metrics:
        column = metric if metric == "axis" else f"{metric}_log1p_cp10k"
        values_by_condition = {
            condition: [
                float(row[column])
                for row in rows
                if row["condition"] == condition
            ]
            for condition in CONDITIONS
        }
        values = [
            values_by_condition[condition][index]
            for condition in CONDITIONS
            for index in range(len(values_by_condition[condition]))
        ]
        ordered_experiments = 0
        for experiment in sorted({row["experiment"] for row in rows}):
            condition_values = [
                float(
                    next(
                        row[column]
                        for row in rows
                        if row["experiment"] == experiment
                        and row["condition"] == condition
                    )
                )
                for condition in CONDITIONS
            ]
            ordered_experiments += (
                condition_values[0]
                < condition_values[1]
                < condition_values[2]
            )
        q_value, p_value = friedman_test(values_by_condition)
        summary_rows.append(
            {
                "metric": metric,
                "healthy_mean": mean(values_by_condition["Healthy"]),
                "uc_non_inflamed_mean": mean(values_by_condition["UC_non_inflamed"]),
                "uc_inflamed_mean": mean(values_by_condition["UC_inflamed"]),
                "healthy_median": median(values_by_condition["Healthy"]),
                "uc_non_inflamed_median": median(values_by_condition["UC_non_inflamed"]),
                "uc_inflamed_median": median(values_by_condition["UC_inflamed"]),
                "ordered_experiments": ordered_experiments,
                "experiments": len({row["experiment"] for row in rows}),
                "friedman_chi_square": q_value,
                "friedman_p": p_value,
                "minimum": min(values),
                "maximum": max(values),
            }
        )

    gene_rows = [row for row in summary_rows if row["metric"] != "axis"]
    gene_adjusted = bh_adjust(
        [float(row["friedman_p"]) for row in gene_rows]
    )
    for row, value in zip(gene_rows, gene_adjusted):
        row["friedman_bh"] = value
    for row in summary_rows:
        if row["metric"] == "axis":
            row["friedman_bh"] = row["friedman_p"]

    output_path = OUTDIR / f"GSE116222_condition_summary{output_suffix}.tsv"
    with output_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(summary_rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(summary_rows)
    print(f"Input: {input_path}")
    print(f"Wrote: {output_path}")


if __name__ == "__main__":
    main()
