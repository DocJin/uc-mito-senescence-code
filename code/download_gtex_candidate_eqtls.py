#!/usr/bin/env python3
"""Download GTEx v10 candidate-gene eQTLs from the public portal API."""

from __future__ import annotations

import csv
import json
import time
import urllib.parse
import urllib.request
from pathlib import Path


BASE_URL = "https://gtexportal.org/api/v2/association/singleTissueEqtl"
OUTDIR = Path("data/external_strengthening/gtex")
GENES = {
    "MTHFD2": "ENSG00000065911.13",
    "ME2": "ENSG00000082212.13",
}
TISSUES = ("Colon_Sigmoid", "Colon_Transverse")


def fetch_json(url: str, retries: int = 5) -> dict:
    last_error: Exception | None = None
    for attempt in range(1, retries + 1):
        try:
            request = urllib.request.Request(
                url,
                headers={
                    "User-Agent": "codex-uc-mito-research/1.0",
                    "Accept": "application/json",
                },
            )
            with urllib.request.urlopen(request, timeout=120) as response:
                return json.loads(response.read().decode("utf-8"))
        except Exception as error:  # noqa: BLE001
            last_error = error
            if attempt < retries:
                time.sleep(2 * attempt)
    raise RuntimeError(f"Failed to fetch {url}: {last_error}")


def main() -> None:
    OUTDIR.mkdir(parents=True, exist_ok=True)
    records: list[dict] = []
    manifest: list[dict] = []
    for gene_symbol, gencode_id in GENES.items():
        query = urllib.parse.urlencode(
            [
                ("gencodeId", gencode_id),
                *[("tissueSiteDetailId", tissue) for tissue in TISSUES],
                ("datasetId", "gtex_v10"),
                ("itemsPerPage", "100000"),
            ]
        )
        url = f"{BASE_URL}?{query}"
        payload = fetch_json(url)
        data = payload.get("data", [])
        manifest.append(
            {
                "gene": gene_symbol,
                "gencode_id": gencode_id,
                "url": url,
                "records": len(data),
                "paging": payload.get("paging_info", {}),
            }
        )
        records.extend(data)

    records.sort(
        key=lambda row: (
            row["geneSymbol"],
            row["tissueSiteDetailId"],
            float(row["pValue"]),
            int(row["pos"]),
        )
    )
    fieldnames = [
        "geneSymbol",
        "gencodeId",
        "tissueSiteDetailId",
        "ontologyId",
        "chromosome",
        "pos",
        "variantId",
        "snpId",
        "pValue",
        "nes",
        "datasetId",
    ]
    output = OUTDIR / "GTEx_v10_candidate_colon_significant_eqtls.tsv"
    with output.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(
            {key: row.get(key, "") for key in fieldnames} for row in records
        )
    (OUTDIR / "GTEx_v10_candidate_colon_eqtl_api_manifest.json").write_text(
        json.dumps(manifest, indent=2),
        encoding="utf-8",
    )
    print(f"Wrote {len(records)} eQTL rows to {output}")
    for item in manifest:
        print(
            f"{item['gene']}: {item['records']} significant eQTL rows "
            f"across {len(TISSUES)} colon tissues"
        )


if __name__ == "__main__":
    main()
