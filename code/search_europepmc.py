#!/usr/bin/env python3
"""Run reproducible targeted Europe PMC searches with the standard library."""

from __future__ import annotations

import argparse
import csv
import json
import time
import urllib.parse
import urllib.request
from pathlib import Path


DEFAULT_QUERIES = (
    '"ulcerative colitis" AND mitochondria AND senescence',
    'MTHFD2 AND "ulcerative colitis"',
    '"malic enzyme 2" AND colitis',
    '"ulcerative colitis" AND "single-cell"',
    '"ulcerative colitis" AND mitochondrial AND epithelial',
)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--query", action="append", default=[])
    parser.add_argument("--page-size", type=int, default=20)
    parser.add_argument("--outdir", required=True, type=Path)
    return parser.parse_args()


def search(query: str, page_size: int) -> dict:
    params = urllib.parse.urlencode(
        {
            "query": query,
            "format": "json",
            "pageSize": page_size,
            "resultType": "core",
        }
    )
    request = urllib.request.Request(
        f"https://www.ebi.ac.uk/europepmc/webservices/rest/search?{params}",
        headers={"User-Agent": "codex-uc-mito-research/0.1"},
    )
    with urllib.request.urlopen(request, timeout=60) as response:
        return json.load(response)


def main() -> None:
    args = parse_args()
    queries = args.query or list(DEFAULT_QUERIES)
    args.outdir.mkdir(parents=True, exist_ok=True)

    all_rows: list[dict[str, object]] = []
    for index, query in enumerate(queries, start=1):
        payload = search(query, args.page_size)
        (args.outdir / f"europepmc_query_{index:02d}.json").write_text(
            json.dumps(payload, ensure_ascii=False, indent=2),
            encoding="utf-8",
        )
        for result in payload.get("resultList", {}).get("result", []):
            all_rows.append(
                {
                    "query": query,
                    "pmid": result.get("pmid", ""),
                    "pmcid": result.get("pmcid", ""),
                    "doi": result.get("doi", ""),
                    "title": result.get("title", ""),
                    "authors": result.get("authorString", ""),
                    "journal": result.get("journalTitle", ""),
                    "year": result.get("pubYear", ""),
                    "cited_by": result.get("citedByCount", ""),
                    "abstract": result.get("abstractText", ""),
                }
            )
        time.sleep(1)

    output = args.outdir / "europepmc_results.tsv"
    with output.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(all_rows[0]) if all_rows else [])
        if all_rows:
            writer.writeheader()
            writer.writerows(all_rows)
    print(f"Wrote {len(all_rows)} records to {output}")


if __name__ == "__main__":
    main()
