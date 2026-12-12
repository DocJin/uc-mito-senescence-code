#!/usr/bin/env python3
"""Extract target genes from the GSE125527 sparse UMI table."""

from __future__ import annotations

import csv
import gzip
import itertools
import math
import sys
from collections import Counter, defaultdict
from pathlib import Path


SUPPL = Path("data/geo/suppl")
OUTDIR = Path("outputs/single_cell")
TARGETS = {"MTHFD2", "ME2", "PYCR1", "CAT", "SOD2", "GPX4"}


def read_single_column(path: Path) -> list[str]:
    with gzip.open(path, "rt", encoding="utf-8-sig") as handle:
        return [line.strip() for line in handle if line.strip()]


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


def exact_permutation_p(case_values: list[float], control_values: list[float]) -> float:
    all_values = case_values + control_values
    n_case = len(case_values)
    observed = sum(case_values) / n_case - sum(control_values) / len(control_values)
    total = 0
    extreme = 0
    for case_indices in itertools.combinations(range(len(all_values)), n_case):
        selected = set(case_indices)
        case_mean = sum(all_values[index] for index in selected) / n_case
        control_mean = sum(
            all_values[index]
            for index in range(len(all_values))
            if index not in selected
        ) / (len(all_values) - n_case)
        total += 1
        if abs(case_mean - control_mean) >= abs(observed) - 1e-12:
            extreme += 1
    return extreme / total


def main() -> None:
    OUTDIR.mkdir(parents=True, exist_ok=True)
    input_path = (
        Path(sys.argv[1])
        if len(sys.argv) > 1
        else SUPPL / "GSE125527_UMI_cell_table_sparse.csv.gz"
    )
    output_suffix = "_prefix" if "prefix" in input_path.name else ""
    genes = read_single_column(SUPPL / "GSE125527_gene_id_rownames.csv.gz")
    cells = read_single_column(SUPPL / "GSE125527_cell_id_colnames.csv.gz")
    target_index = {
        gene: index + 1
        for index, gene in enumerate(genes)
        if gene in TARGETS
    }

    cell_metadata: dict[str, tuple[str, str, str, str]] = {}
    with gzip.open(
        SUPPL / "GSE125527_cell_metadata.csv.gz",
        "rt",
        encoding="utf-8-sig",
        newline="",
    ) as handle:
        reader = csv.reader(handle)
        next(reader)
        for row in reader:
            if len(row) != 6:
                raise ValueError(f"Unexpected metadata row width: {len(row)}")
            _, cell_id, patient, tissue, disease, cell_type = row
            cell_metadata[cell_id] = (patient, tissue, disease, cell_type)

    library_sizes = [0.0] * (len(cells) + 1)
    target_values = {
        gene: [0.0] * (len(cells) + 1) for gene in target_index
    }

    with gzip.open(
        input_path,
        "rt",
        encoding="ascii",
        newline="",
    ) as handle:
        reader = csv.reader(handle)
        header = next(reader)
        if header != ["row", "col", "value"]:
            raise ValueError(f"Unexpected sparse matrix header: {header}")
        row_to_gene = {index: gene for gene, index in target_index.items()}
        try:
            for row_index, column_index, value_text in reader:
                row_number = int(row_index)
                column_number = int(column_index)
                value = float(value_text)
                library_sizes[column_number] += value
                gene = row_to_gene.get(row_number)
                if gene is not None:
                    target_values[gene][column_number] += value
        except (EOFError, OSError):
            if "prefix" not in input_path.name:
                raise

    normalized_rows = []
    proportion_rows = []
    pseudobulk_counts: dict[tuple[str, str], Counter[str]] = defaultdict(Counter)
    pseudobulk_library: Counter[tuple[str, str]] = Counter()
    pseudobulk_cells: Counter[tuple[str, str]] = Counter()
    expressing_cells: dict[tuple[str, str], Counter[str]] = defaultdict(Counter)

    for column_number, cell_id in enumerate(cells, start=1):
        metadata = cell_metadata.get(cell_id)
        if metadata is None:
            raise ValueError(f"Missing cell metadata for {cell_id}")
        patient, tissue, disease, cell_type = metadata
        library = library_sizes[column_number]
        normalized = {
            gene: math.log1p(
                target_values[gene][column_number] / library * 10_000
            )
            if library > 0
            else 0.0
            for gene in target_index
        }
        normalized_rows.append(
            {
                "cell_id": cell_id,
                "patient": patient,
                "tissue": tissue,
                "disease": disease,
                "cell_type": cell_type,
                "library_size": library,
                **{f"{gene}_cp10k_log1p": normalized[gene] for gene in target_index},
            }
        )
        if tissue != "R":
            continue
        key = (patient, cell_type)
        pseudobulk_library[key] += library
        pseudobulk_cells[key] += 1
        for gene in target_index:
            value = target_values[gene][column_number]
            pseudobulk_counts[key][gene] += value
            if value > 0:
                expressing_cells[key][gene] += 1

    normalized_path = OUTDIR / (
        f"GSE125527_cell_target_expression{output_suffix}.tsv.gz"
    )
    with gzip.open(normalized_path, "wt", encoding="utf-8", newline="") as handle:
        fieldnames = list(normalized_rows[0])
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(normalized_rows)

    for (patient, cell_type), library in sorted(pseudobulk_library.items()):
        if library <= 0:
            continue
        row = {
            "patient": patient,
            "cell_type": cell_type,
            "cells": pseudobulk_cells[(patient, cell_type)],
            "library_size": library,
        }
        disease_values = {
            metadata[2]
            for cell_id, metadata in cell_metadata.items()
            if metadata[0] == patient
        }
        row["disease"] = next(iter(disease_values))
        for gene in target_index:
            count = pseudobulk_counts[(patient, cell_type)][gene]
            row[f"{gene}_log1p_cp10k"] = math.log1p(count / library * 10_000)
            row[f"{gene}_percent_expressing"] = (
                expressing_cells[(patient, cell_type)][gene]
                / pseudobulk_cells[(patient, cell_type)]
            )
        proportion_rows.append(row)

    pseudobulk_path = OUTDIR / (
        f"GSE125527_patient_celltype_pseudobulk{output_suffix}.tsv"
    )
    with pseudobulk_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=list(proportion_rows[0]),
            delimiter="\t",
        )
        writer.writeheader()
        writer.writerows(proportion_rows)

    cell_count_rows = []
    count_groups: dict[tuple[str, str, str], list[str]] = defaultdict(list)
    for row in normalized_rows:
        if row["tissue"] != "R":
            continue
        key = (row["disease"], row["cell_type"], row["patient"])
        count_groups[key].append(row["cell_id"])
    for (disease, cell_type, patient), cell_ids in sorted(count_groups.items()):
        cell_count_rows.append(
            {
                "disease": disease,
                "cell_type": cell_type,
                "patient": patient,
                "cells": len(cell_ids),
            }
        )
    counts_path = OUTDIR / f"GSE125527_rectal_celltype_counts{output_suffix}.tsv"
    with counts_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=list(cell_count_rows[0]),
            delimiter="\t",
        )
        writer.writeheader()
        writer.writerows(cell_count_rows)

    test_rows = []
    for gene in target_index:
        column = f"{gene}_log1p_cp10k"
        for cell_type in sorted({row["cell_type"] for row in proportion_rows}):
            cases = [
                float(row[column])
                for row in proportion_rows
                if row["cell_type"] == cell_type and row["disease"] == "diseased"
            ]
            controls = [
                float(row[column])
                for row in proportion_rows
                if row["cell_type"] == cell_type and row["disease"] == "healthy"
            ]
            if len(cases) < 2 or len(controls) < 2:
                continue
            p_value = exact_permutation_p(cases, controls)
            test_rows.append(
                {
                    "gene": gene,
                    "cell_type": cell_type,
                    "case_participants": len(cases),
                    "control_participants": len(controls),
                    "case_mean": sum(cases) / len(cases),
                    "control_mean": sum(controls) / len(controls),
                    "difference": sum(cases) / len(cases)
                    - sum(controls) / len(controls),
                    "exact_permutation_p": p_value,
                }
            )

    adjusted = bh_adjust([float(row["exact_permutation_p"]) for row in test_rows])
    for row, value in zip(test_rows, adjusted):
        row["bh_fdr"] = value
    tests_path = OUTDIR / (
        f"GSE125527_target_celltype_tests{output_suffix}.tsv"
    )
    with tests_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(test_rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(test_rows)

    axis_rows = []
    for cell_type in sorted({row["cell_type"] for row in proportion_rows}):
        cases = [
            float(row["MTHFD2_log1p_cp10k"]) - float(row["ME2_log1p_cp10k"])
            for row in proportion_rows
            if row["cell_type"] == cell_type and row["disease"] == "diseased"
        ]
        controls = [
            float(row["MTHFD2_log1p_cp10k"]) - float(row["ME2_log1p_cp10k"])
            for row in proportion_rows
            if row["cell_type"] == cell_type and row["disease"] == "healthy"
        ]
        if len(cases) < 2 or len(controls) < 2:
            continue
        axis_rows.append(
            {
                "cell_type": cell_type,
                "case_participants": len(cases),
                "control_participants": len(controls),
                "case_mean_axis": sum(cases) / len(cases),
                "control_mean_axis": sum(controls) / len(controls),
                "mean_difference": sum(cases) / len(cases)
                - sum(controls) / len(controls),
                "exact_permutation_p": exact_permutation_p(cases, controls),
            }
        )
    axis_adjusted = bh_adjust(
        [float(row["exact_permutation_p"]) for row in axis_rows]
    )
    for row, value in zip(axis_rows, axis_adjusted):
        row["bh_fdr"] = value
    axis_path = OUTDIR / f"GSE125527_axis_tests{output_suffix}.tsv"
    with axis_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=list(axis_rows[0]),
            delimiter="\t",
        )
        writer.writeheader()
        writer.writerows(axis_rows)

    print(f"Target genes: {target_index}")
    print(f"Wrote: {normalized_path}")
    print(f"Wrote: {pseudobulk_path}")
    print(f"Wrote: {counts_path}")
    print(f"Wrote: {tests_path}")
    print(f"Wrote: {axis_path}")


if __name__ == "__main__":
    main()
