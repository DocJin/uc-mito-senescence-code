#!/usr/bin/env python3
"""Download GEO platform annotation files with verified range requests."""

from __future__ import annotations

import os
import sys
from pathlib import Path

from download_geo_http import fetch_range


FILES = (
    ("GPL570", "GPLnnn", 8_471_521),
    ("GPL13158", "GPL13nnn", 8_313_277),
    ("GPL6244", "GPL6nnn", 7_193_437),
    ("GPL6480", "GPL6nnn", 7_380_104),
)


def main() -> None:
    if len(sys.argv) != 2:
        raise SystemExit("Usage: download_geo_annotations.py <outdir>")
    outdir = Path(sys.argv[1])
    outdir.mkdir(parents=True, exist_ok=True)
    chunk_size = 1024 * 1024

    for accession, group, expected_size in FILES:
        filename = f"{accession}.annot.gz"
        destination = outdir / filename
        partial = outdir / f"{filename}.part"
        if destination.exists() and destination.stat().st_size == expected_size:
            print(f"{accession}: already complete")
            continue
        url = (
            "https://ftp.ncbi.nlm.nih.gov/geo/platforms/"
            f"{group}/{accession}/annot/{filename}"
        )
        ranges = [
            (start, min(start + chunk_size - 1, expected_size - 1))
            for start in range(0, expected_size, chunk_size)
        ]
        from concurrent.futures import ThreadPoolExecutor

        with ThreadPoolExecutor(max_workers=4) as executor:
            chunks = list(executor.map(lambda r: fetch_range(url, *r), ranges))
        with partial.open("wb") as handle:
            handle.writelines(chunks)
        if partial.stat().st_size != expected_size:
            raise RuntimeError(f"{accession}: size mismatch")
        os.replace(partial, destination)
        print(f"{accession}: complete")


if __name__ == "__main__":
    main()
