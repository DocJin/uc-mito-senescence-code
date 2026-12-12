#!/usr/bin/env python3
"""Download GEO files with verified parallel HTTP range requests."""

from __future__ import annotations

import argparse
import http.client
import os
import ssl
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from urllib.parse import urlparse


DEFAULT_FILES = (
    ("GSE75214", "GSE75nnn", 34_902_052),
    ("GSE87466", "GSE87nnn", 16_168_815),
    ("GSE38713", "GSE38nnn", 12_860_130),
    ("GSE179285", "GSE179nnn", 55_070_044),
    ("GSE16879", "GSE16nnn", 13_614_374),
)


def fetch_range(url: str, start: int, end: int, retries: int = 6) -> bytes:
    expected = end - start + 1
    context = ssl._create_unverified_context()
    parsed = urlparse(url)
    request_path = parsed.path
    if parsed.query:
        request_path = f"{request_path}?{parsed.query}"
    last_error: Exception | None = None
    for attempt in range(1, retries + 1):
        try:
            connection = http.client.HTTPSConnection(
                parsed.hostname,
                parsed.port or 443,
                timeout=60,
                context=context,
            )
            try:
                connection.request(
                    "GET",
                    request_path,
                    headers={
                        "Range": f"bytes={start}-{end}",
                        "User-Agent": "codex-uc-mito-research/1.0",
                        "Accept-Encoding": "identity",
                    },
                )
                response = connection.getresponse()
                if response.status == 429:
                    retry_after = response.getheader("Retry-After")
                    delay = int(retry_after) if retry_after and retry_after.isdigit() else 15
                    time.sleep(min(delay, 120))
                if response.status != 206:
                    raise RuntimeError(
                        f"Expected HTTP 206, received {response.status}"
                    )
                data = response.read(expected + 1)
            finally:
                connection.close()
            if len(data) != expected:
                raise RuntimeError(
                    f"Range {start}-{end}: expected {expected} bytes, got {len(data)}"
                )
            return data
        except Exception as error:  # noqa: BLE001
            last_error = error
            if attempt < retries:
                time.sleep(min(2 * attempt, 10))
    raise RuntimeError(f"Range {start}-{end} failed: {last_error}")


def download_file(
    accession: str,
    group: str,
    expected_size: int,
    matrix_dir: Path,
    chunk_size: int,
    workers: int,
) -> None:
    filename = f"{accession}_series_matrix.txt.gz"
    destination = matrix_dir / filename
    partial = matrix_dir / f"{filename}.part"
    url = (
        "https://ftp.ncbi.nlm.nih.gov/geo/series/"
        f"{group}/{accession}/matrix/{filename}"
    )

    if destination.exists() and destination.stat().st_size == expected_size:
        print(f"{accession}: already complete ({expected_size:,} bytes)")
        return

    ranges = [
        (start, min(start + chunk_size - 1, expected_size - 1))
        for start in range(0, expected_size, chunk_size)
    ]
    print(f"{accession}: {expected_size:,} bytes in {len(ranges)} ranges")

    results: dict[int, bytes] = {}
    with ThreadPoolExecutor(max_workers=workers) as executor:
        futures = {
            executor.submit(fetch_range, url, start, end): index
            for index, (start, end) in enumerate(ranges)
        }
        completed = 0
        for future in as_completed(futures):
            index = futures[future]
            results[index] = future.result()
            completed += len(results[index])
            if completed % (10 * chunk_size) < chunk_size:
                print(f"{accession}: {completed / expected_size:.1%}")

    received = sum(len(data) for data in results.values())
    if received != expected_size:
        raise RuntimeError(
            f"{accession}: assembled size mismatch: {received} != {expected_size}"
        )

    with partial.open("wb") as handle:
        for index in range(len(ranges)):
            handle.write(results[index])
    if partial.stat().st_size != expected_size:
        raise RuntimeError(f"{accession}: partial file size mismatch")
    os.replace(partial, destination)
    print(f"{accession}: complete -> {destination}")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--matrix-dir", required=True, type=Path)
    parser.add_argument("--chunk-mib", type=int, default=1)
    parser.add_argument("--workers", type=int, default=6)
    parser.add_argument("--accession", action="append", default=[])
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    args.matrix_dir.mkdir(parents=True, exist_ok=True)
    requested = set(args.accession)
    for accession, group, expected_size in DEFAULT_FILES:
        if requested and accession not in requested:
            continue
        download_file(
            accession=accession,
            group=group,
            expected_size=expected_size,
            matrix_dir=args.matrix_dir,
            chunk_size=args.chunk_mib * 1024 * 1024,
            workers=args.workers,
        )


if __name__ == "__main__":
    main()
