#!/usr/bin/env python3
"""Estimate specificity of compact L1000CDS2 signature recovery."""

from __future__ import annotations

import csv
import json
import random
import time
import urllib.request
from pathlib import Path


META_PATH = Path("outputs/discovery/discovery_meta_analysis.tsv")
OUTDIR = Path("outputs/strengthening")
CACHE = Path("data/external_strengthening/drugs/l1000cds2_negative_controls")
ENDPOINT = "https://maayanlab.cloud/L1000CDS2/query2"
SEED = 20261212
N_CONTROLS = 10
GUT_CELLS = {"HT29", "HCT116", "CACO2", "SW480", "COLO205"}


def post_signature(up_genes: list[str], down_genes: list[str]) -> dict:
    payload = {
        "data": {"upGenes": up_genes, "dnGenes": down_genes},
        "config": {
            "aggravate": False,
            "share": False,
            "combination": False,
            "db-version": "cpcd-gse70138-v1.0",
            "includeLessSignificant": False,
            "searchMethod": "geneSet",
        },
    }
    data = json.dumps(payload).encode("utf-8")
    last_error = None
    for attempt in range(1, 6):
        try:
            request = urllib.request.Request(
                ENDPOINT,
                data=data,
                method="POST",
                headers={
                    "Content-Type": "application/json",
                    "User-Agent": "codex-uc-mito-research/1.0",
                },
            )
            with urllib.request.urlopen(request, timeout=180) as response:
                return json.loads(response.read().decode("utf-8"))
        except Exception as error:  # noqa: BLE001
            last_error = error
            time.sleep(3 * attempt)
    raise RuntimeError(f"L1000CDS2 query failed: {last_error}")


def main() -> None:
    OUTDIR.mkdir(parents=True, exist_ok=True)
    CACHE.mkdir(parents=True, exist_ok=True)
    rng = random.Random(SEED)
    with META_PATH.open("r", encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    background = [
        row["gene"]
        for row in rows
        if float(row["fdr"]) > 0.2 and abs(float(row["meta_logFC"])) < 0.2
    ]
    if len(background) < 300:
        raise ValueError("Insufficient low-signal background genes")

    controls = []
    summary = []
    for index in range(1, N_CONTROLS + 1):
        genes = rng.sample(background, 300)
        up_genes = genes[:150]
        down_genes = genes[150:]
        cache_path = CACHE / f"random_{index:02d}.json"
        if cache_path.exists():
            response = json.loads(cache_path.read_text(encoding="utf-8"))
        else:
            response = post_signature(up_genes, down_genes)
            cache_path.write_text(
                json.dumps(response, indent=2),
                encoding="utf-8",
            )
        hits = response.get("topMeta", [])
        scores = [float(hit["score"]) for hit in hits]
        gut_hits = sum(hit.get("cell_id") in GUT_CELLS for hit in hits)
        summary.append(
            {
                "control_id": f"random_{index:02d}",
                "up_genes": 150,
                "down_genes": 150,
                "returned_hits": len(hits),
                "max_score": max(scores) if scores else 0,
                "mean_score": sum(scores) / len(scores) if scores else 0,
                "gut_cell_hits": gut_hits,
            }
        )
        controls.append(
            {
                "control_id": f"random_{index:02d}",
                "up_genes": up_genes,
                "down_genes": down_genes,
                "share_id": response.get("shareId", ""),
            }
        )
    with (OUTDIR / "L1000CDS2_negative_controls.tsv").open(
        "w", encoding="utf-8", newline=""
    ) as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=list(summary[0]),
            delimiter="\t",
        )
        writer.writeheader()
        writer.writerows(summary)
    (CACHE / "control_signatures.json").write_text(
        json.dumps(controls, indent=2),
        encoding="utf-8",
    )
    print(
        "Control max scores:",
        ", ".join(f"{row['max_score']:.4f}" for row in summary),
    )
    print(
        "Control gut hit counts:",
        ", ".join(str(row["gut_cell_hits"]) for row in summary),
    )


if __name__ == "__main__":
    main()
