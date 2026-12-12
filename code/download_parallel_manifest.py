#!/usr/bin/env python3
"""Download multiple files with file-level and range-level parallelism."""

from __future__ import annotations

import argparse
import csv
import os
import shutil
import socket
import sys
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

from download_geo_http import fetch_range


def force_ipv4() -> None:
    """Avoid NCBI nodes that intermittently return 503 or stall requests."""
    original = socket.getaddrinfo
    validated_ncbi_ips = os.environ.get(
        "NCBI_FTP_IPV4",
        "130.14.250.7,130.14.250.11,130.14.250.12,130.14.250.13,130.14.250.31",
    ).split(",")

    def ipv4_getaddrinfo(*args, **kwargs):
        host = str(args[0]) if args else ""
        if host == "ftp.ncbi.nlm.nih.gov":
            results = []
            for ip in validated_ncbi_ips:
                results.extend(original(ip.strip(), *args[1:], **kwargs))
            return [
                result
                for result in results
                if result[0] == socket.AF_INET
            ]
        return [
            result
            for result in original(*args, **kwargs)
            if result[0] == socket.AF_INET
        ]

    socket.getaddrinfo = ipv4_getaddrinfo


def download_file(
    url: str,
    path: Path,
    expected_size: int,
    workers: int,
    chunk_kib: int,
    parts_tag: str,
    retries: int,
    reuse_parts_tag: str | None,
    reuse_chunk_kib: int,
) -> None:
    if path.exists() and path.stat().st_size == expected_size:
        print(f"SKIP {path.name}: complete")
        return

    path.parent.mkdir(parents=True, exist_ok=True)
    parts = path.parent / f".{path.name}.{parts_tag}"
    parts.mkdir(parents=True, exist_ok=True)
    reuse_parts = (
        path.parent / f".{path.name}.{reuse_parts_tag}"
        if reuse_parts_tag
        else None
    )

    chunk = chunk_kib * 1024
    reuse_chunk = reuse_chunk_kib * 1024
    ranges = [
        (index, start, min(start + chunk - 1, expected_size - 1))
        for index, start in enumerate(range(0, expected_size, chunk))
    ]

    def fetch_and_store(item: tuple[int, int, int]) -> None:
        index, start, end = item
        chunk_path = parts / f"{index:06d}.part"
        expected = end - start + 1
        if chunk_path.exists() and chunk_path.stat().st_size == expected:
            return
        if reuse_parts is not None:
            large_index = start // reuse_chunk
            large_start = large_index * reuse_chunk
            large_expected = min(reuse_chunk, expected_size - large_start)
            large_path = reuse_parts / f"{large_index:05d}.part"
            if (
                large_path.exists()
                and large_path.stat().st_size == large_expected
            ):
                with large_path.open("rb") as source:
                    source.seek(start - large_start)
                    reused = source.read(expected)
                if len(reused) == expected:
                    chunk_path.write_bytes(reused)
                    return
        data = fetch_range(url, start, end, retries=retries)
        chunk_path.write_bytes(data)

    print(f"START {path.name}: {expected_size:,} bytes, {len(ranges)} ranges")
    with ThreadPoolExecutor(max_workers=workers) as executor:
        futures = [executor.submit(fetch_and_store, item) for item in ranges]
        for future in as_completed(futures):
            future.result()

    partial = path.with_suffix(path.suffix + ".part")
    with partial.open("wb") as output:
        for index, _, _ in ranges:
            chunk_path = parts / f"{index:06d}.part"
            with chunk_path.open("rb") as source:
                shutil.copyfileobj(source, output, length=1024 * 1024)
    if partial.stat().st_size != expected_size:
        raise RuntimeError(
            f"{path.name}: assembled size {partial.stat().st_size} != {expected_size}"
        )
    os.replace(partial, path)
    shutil.rmtree(parts)
    print(f"DONE {path.name}: {expected_size:,} bytes")


def main() -> None:
    force_ipv4()
    parser = argparse.ArgumentParser()
    parser.add_argument("--manifest", required=True, type=Path)
    parser.add_argument("--file-workers", type=int, default=3)
    parser.add_argument("--range-workers", type=int, default=8)
    parser.add_argument("--chunk-kib", type=int, default=4096)
    parser.add_argument("--parts-tag", default="parts")
    parser.add_argument("--retries", type=int, default=6)
    parser.add_argument("--reuse-parts-tag")
    parser.add_argument("--reuse-chunk-kib", type=int, default=4096)
    args = parser.parse_args()

    with args.manifest.open("r", encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))

    errors: list[str] = []
    with ThreadPoolExecutor(max_workers=args.file_workers) as executor:
        futures = {
            executor.submit(
                download_file,
                row["url"],
                Path(row["path"]),
                int(row["expected_size"]),
                args.range_workers,
                args.chunk_kib,
                args.parts_tag,
                args.retries,
                args.reuse_parts_tag,
                args.reuse_chunk_kib,
            ): row
            for row in rows
        }
        for future in as_completed(futures):
            row = futures[future]
            try:
                future.result()
            except Exception as error:  # noqa: BLE001
                message = f"{row['path']}: {error}"
                print(f"FAIL {message}", file=sys.stderr)
                errors.append(message)

    if errors:
        raise SystemExit("\n".join(errors))


if __name__ == "__main__":
    main()

