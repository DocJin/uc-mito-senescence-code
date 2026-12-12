#!/usr/bin/env python3
"""Build a compact epithelial matrix for scTenifoldKnk virtual knockouts."""

from __future__ import annotations

import csv
import gzip
import json
import random
from pathlib import Path

import numpy as np


INPUT = Path("data/geo/suppl/GSE116222_Expression_matrix.txt.gz")
OUTDIR = Path("outputs/strengthening/virtual_knockout")
N_CELLS = 800
N_GENES = 1_000
SEED = 20261212
CORE_GENES = {
    "MTHFD2",
    "ME2",
    "CAT",
    "COX5B",
    "PINK1",
    "NBR1",
    "UCP2",
    "SOD2",
    "PYCR1",
    "GPX4",
}


def iter_rows(path: Path):
    with gzip.open(path, "rt", encoding="utf-8", newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        header = next(reader)
        for row in reader:
            yield row, header


def main() -> None:
    OUTDIR.mkdir(parents=True, exist_ok=True)
    rng = random.Random(SEED)

    with gzip.open(INPUT, "rt", encoding="utf-8", newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        header = next(reader)
        selected_indices = sorted(rng.sample(range(len(header)), N_CELLS))
        selected_cells = [header[index] for index in selected_indices]

        library_sizes = np.zeros(N_CELLS, dtype=np.float64)
        genes: list[str] = []
        for row in reader:
            genes.append(row[0])
            values = np.fromiter(
                (float(value) for value in row[1:]),
                dtype=np.float64,
                count=len(header),
            )
            library_sizes += values[selected_indices]

    if np.any(library_sizes <= 0):
        raise ValueError("Selected cells include a zero library")

    gene_sums = np.zeros(len(genes), dtype=np.float64)
    gene_sumsq = np.zeros(len(genes), dtype=np.float64)
    with gzip.open(INPUT, "rt", encoding="utf-8", newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        next(reader)
        for gene_index, row in enumerate(reader):
            values = np.fromiter(
                (float(value) for value in row[1:]),
                dtype=np.float64,
                count=len(header),
            )[selected_indices]
            normalized = np.log1p(values / library_sizes * 10_000)
            gene_sums[gene_index] = normalized.sum()
            gene_sumsq[gene_index] = np.square(normalized).sum()

    variances = gene_sumsq / N_CELLS - np.square(gene_sums / N_CELLS)
    order = np.argsort(variances)[::-1]
    selected_genes: list[str] = []
    for index in order:
        gene = genes[index]
        if gene not in selected_genes:
            selected_genes.append(gene)
        if len(selected_genes) >= N_GENES:
            break
    for gene in sorted(CORE_GENES):
        if gene in genes and gene not in selected_genes:
            selected_genes.append(gene)
    selected_gene_set = set(selected_genes)
    selected_gene_order = {gene: index for index, gene in enumerate(selected_genes)}
    matrix = np.zeros((len(selected_genes), N_CELLS), dtype=np.float32)

    with gzip.open(INPUT, "rt", encoding="utf-8", newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        next(reader)
        for row in reader:
            gene = row[0]
            if gene not in selected_gene_set:
                continue
            values = np.fromiter(
                (float(value) for value in row[1:]),
                dtype=np.float64,
                count=len(header),
            )[selected_indices]
            matrix[selected_gene_order[gene]] = values

    output = OUTDIR / "GSE116222_epithelial_800cells_1000genes.tsv"
    with output.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["gene", *selected_cells])
        for gene, values in zip(selected_genes, matrix):
            writer.writerow([gene, *[f"{value:.6f}" for value in values]])

    manifest = {
        "source": str(INPUT),
        "output": str(output),
        "seed": SEED,
        "cells": len(selected_cells),
        "genes": len(selected_genes),
        "candidate_genes_present": sorted(selected_gene_set & CORE_GENES),
        "matrix_shape": [len(selected_genes), len(selected_cells)],
        "normalization": (
            "HVGs selected by log1p(CP10K) variance; raw counts exported "
            "for scTenifoldKnk"
        ),
    }
    (OUTDIR / "input_manifest.json").write_text(
        json.dumps(manifest, indent=2),
        encoding="utf-8",
    )
    print(
        f"Wrote {output}: {len(selected_genes)} genes x "
        f"{len(selected_cells)} cells"
    )


if __name__ == "__main__":
    main()
