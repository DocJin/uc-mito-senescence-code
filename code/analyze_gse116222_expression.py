#!/usr/bin/env python3
"""Extract target-gene expression from the GSE116222 dense matrix."""

from __future__ import annotations

import csv
import gzip
import math
import sys
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np


INPUT = Path("data/geo/suppl/GSE116222_Expression_matrix.txt.gz")
OUTDIR = Path("outputs/single_cell")
TARGETS = {"MTHFD2", "ME2", "PYCR1", "CAT", "SOD2", "GPX4"}


def condition_from_suffix(suffix: str) -> tuple[str, str]:
    experiment = suffix[0]
    condition_code = suffix[1:]
    condition = {
        "1": "Healthy",
        "2": "UC_non_inflamed",
        "3": "UC_inflamed",
    }[condition_code]
    return experiment, condition


def main() -> None:
    OUTDIR.mkdir(parents=True, exist_ok=True)
    input_path = Path(sys.argv[1]) if len(sys.argv) > 1 else INPUT
    output_suffix = "_prefix" if "prefix" in input_path.name else ""
    with gzip.open(input_path, "rt", encoding="utf-8", newline="") as handle:
        header = handle.readline().rstrip("\r\n").split("\t")
        barcodes = header
        n_cells = len(barcodes)
        library_sizes = np.zeros(n_cells, dtype=np.float64)
        target_counts = {
            gene: np.zeros(n_cells, dtype=np.float64) for gene in TARGETS
        }
        genes_seen = set()

        try:
            for line_number, line in enumerate(handle, start=2):
                gene, separator, value_text = line.rstrip("\r\n").partition("\t")
                if not separator:
                    raise ValueError(
                        f"Line {line_number}: missing tab-separated values"
                    )
                genes_seen.add(gene)
                values = np.fromstring(value_text, sep="\t", dtype=np.float64)
                if len(values) != n_cells:
                    raise ValueError(
                        f"Line {line_number}: expected {n_cells} values, "
                        f"found {len(values)}"
                    )
                library_sizes += values
                if gene in target_counts:
                    target_counts[gene] += values
        except (EOFError, OSError):
            if "prefix" not in input_path.name:
                raise

    cell_rows = []
    sample_pseudobulk = defaultdict(Counter)
    sample_library = Counter()
    sample_cells = Counter()
    sample_expressing = defaultdict(Counter)

    for index, barcode in enumerate(barcodes):
        suffix = barcode.split("-", 1)[1]
        experiment, condition = condition_from_suffix(suffix)
        sample_id = suffix
        library = library_sizes[index]
        row = {
            "barcode": barcode,
            "sample_id": sample_id,
            "condition": condition,
            "library_size": float(library),
        }
        for gene in TARGETS:
            count = float(target_counts[gene][index])
            row[f"{gene}_log1p_cp10k"] = (
                math.log1p(count / library * 10_000) if library > 0 else 0.0
            )
            sample_pseudobulk[(sample_id, condition)][gene] += count
            if count > 0:
                sample_expressing[(sample_id, condition)][gene] += 1
        cell_rows.append(row)
        sample_library[(sample_id, condition)] += library
        sample_cells[(sample_id, condition)] += 1

    cell_path = OUTDIR / (
        f"GSE116222_cell_target_expression{output_suffix}.tsv.gz"
    )
    with gzip.open(cell_path, "wt", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=list(cell_rows[0]),
            delimiter="\t",
        )
        writer.writeheader()
        writer.writerows(cell_rows)

    pseudobulk_rows = []
    for (sample_id, condition), library in sorted(sample_library.items()):
        row = {
            "sample_id": sample_id,
            "condition": condition,
            "cells": sample_cells[(sample_id, condition)],
            "library_size": library,
        }
        for gene in TARGETS:
            count = sample_pseudobulk[(sample_id, condition)][gene]
            row[f"{gene}_log1p_cp10k"] = math.log1p(count / library * 10_000)
            row[f"{gene}_percent_expressing"] = (
                sample_expressing[(sample_id, condition)][gene]
                / sample_cells[(sample_id, condition)]
            )
        pseudobulk_rows.append(row)

    pseudobulk_path = OUTDIR / (
        f"GSE116222_sample_pseudobulk{output_suffix}.tsv"
    )
    with pseudobulk_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=list(pseudobulk_rows[0]),
            delimiter="\t",
        )
        writer.writeheader()
        writer.writerows(pseudobulk_rows)

    print(f"Cells: {n_cells:,}")
    print(f"Genes scanned: {len(genes_seen):,}")
    print(f"Wrote: {cell_path}")
    print(f"Wrote: {pseudobulk_path}")


if __name__ == "__main__":
    main()
