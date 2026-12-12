#!/usr/bin/env python3
"""Extract candidate-gene cis windows from eQTL Catalogue release 8."""

from __future__ import annotations

import json
import csv
from pathlib import Path

import duckdb


OUTDIR = Path("data/external_strengthening/predixcan/eqtl_catalogue_loci")
DATASETS = {
    "GTEx_v10_Colon_Sigmoid_ge": "QTS000015/QTD000226/QTD000226.all.parquet",
    "GTEx_v10_Colon_Transverse_ge": "QTS000015/QTD000231/QTD000231.all.parquet",
}
GENES = {
    "MTHFD2": {
        "chromosome": "2",
        "start": 73_186_172,
        "end": 75_218_432,
        "ensembl_id": "ENSG00000065911",
    },
    "ME2": {
        "chromosome": "18",
        "start": 49_878_664,
        "end": 51_954_257,
        "ensembl_id": "ENSG00000082212",
    },
}
BASE_URL = (
    "https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/r8/sumstats/"
)


def main() -> None:
    OUTDIR.mkdir(parents=True, exist_ok=True)
    con = duckdb.connect()
    con.execute("LOAD httpfs")
    con.execute("SET enable_progress_bar = false")

    inventory: list[dict] = []
    for dataset_name, relative_path in DATASETS.items():
        url = f"{BASE_URL}{relative_path}"
        print(f"Reading schema: {dataset_name}", flush=True)
        schema_cursor = con.execute(
            f"DESCRIBE SELECT * FROM read_parquet('{url}')"
        )
        schema_rows = schema_cursor.fetchall()
        schema_columns = [item[0] for item in schema_cursor.description]
        with (OUTDIR / f"{dataset_name}_parquet_schema.tsv").open(
            "w", encoding="utf-8", newline=""
        ) as handle:
            writer = csv.writer(handle, delimiter="\t")
            writer.writerow(schema_columns)
            writer.writerows(schema_rows)
        for gene, coordinates in GENES.items():
            print(f"Querying {dataset_name} {gene}", flush=True)
            cursor = con.execute(
                """
                SELECT *
                FROM read_parquet(?)
                WHERE chromosome = ?
                  AND position BETWEEN ? AND ?
                ORDER BY position
                """,
                [
                    url,
                    coordinates["chromosome"],
                    coordinates["start"],
                    coordinates["end"],
                ],
            )
            columns = [item[0] for item in cursor.description]
            frame = [list(row) for row in cursor.fetchall()]
            trait_columns = [
                index
                for column in ("gene_id", "molecular_trait_id")
                if column in columns
                for index in [columns.index(column)]
            ]
            gene_rows = [
                row
                for row in frame
                if any(
                    str(row[index]).startswith(coordinates["ensembl_id"])
                    for index in trait_columns
                )
            ]
            output = OUTDIR / f"{dataset_name}_{gene}_1Mb.tsv"
            with output.open("w", encoding="utf-8", newline="") as handle:
                writer = csv.writer(handle, delimiter="\t")
                writer.writerow(columns)
                writer.writerows(gene_rows)
            inventory.append(
                {
                    "dataset": dataset_name,
                    "gene": gene,
                    "url": url,
                    "chromosome": coordinates["chromosome"],
                    "start": coordinates["start"],
                    "end": coordinates["end"],
                    "window_rows": len(frame),
                    "gene_rows": len(gene_rows),
                    "columns": columns,
                    "output": str(output),
                }
            )
            print(
                f"{dataset_name} {gene}: "
                f"{len(gene_rows):,} gene-specific rows from "
                f"{len(frame):,} cis-window rows"
            )
    (OUTDIR / "extraction_manifest.json").write_text(
        json.dumps(inventory, indent=2),
        encoding="utf-8",
    )
    con.close()


if __name__ == "__main__":
    main()
