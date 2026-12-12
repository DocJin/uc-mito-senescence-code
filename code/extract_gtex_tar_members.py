#!/usr/bin/env python3
"""Extract only colon eQTL members from the remote GTEx v10 tar archive."""

from __future__ import annotations

import argparse
import math
import shutil
import sys
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from download_geo_http import fetch_range  # noqa: E402


def read_exact(url: str, start: int, end: int, retries: int = 8) -> bytes:
    return fetch_range(url, start, end, retries=retries)


def parse_tar_header(block: bytes) -> tuple[str, int, str] | None:
    if len(block) != 512 or block == b"\0" * 512:
        return None
    name = block[0:100].split(b"\0", 1)[0].decode("utf-8", errors="replace")
    prefix = block[345:500].split(b"\0", 1)[0].decode(
        "utf-8", errors="replace"
    )
    if prefix:
        name = f"{prefix}/{name}"
    try:
        size_text = block[124:136].split(b"\0", 1)[0].strip() or b"0"
        size = int(size_text, 8)
    except ValueError:
        size = 0
    type_flag = block[156:157].decode("ascii", errors="replace")
    return name, size, type_flag


def download_range_parallel(
    url: str,
    absolute_start: int,
    size: int,
    destination: Path,
    workers: int = 16,
    chunk: int = 256 * 1024,
) -> None:
    destination.parent.mkdir(parents=True, exist_ok=True)
    partial = destination.with_suffix(destination.suffix + ".part")
    chunks = [
        (index, start, min(start + chunk - 1, size - 1))
        for index, start in enumerate(range(0, size, chunk))
    ]
    with partial.open("wb") as handle:
        handle.truncate(size)

    def fetch(item: tuple[int, int, int]) -> tuple[int, bytes]:
        index, start, end = item
        data = read_exact(
            url,
            absolute_start + start,
            absolute_start + end,
        )
        return index, data

    with ThreadPoolExecutor(max_workers=workers) as executor:
        futures = [executor.submit(fetch, item) for item in chunks]
        with partial.open("r+b") as handle:
            for future in as_completed(futures):
                index, data = future.result()
                start = chunks[index][1]
                handle.seek(start)
                handle.write(data)
    if partial.stat().st_size != size:
        raise RuntimeError(
            f"{destination}: expected {size}, got {partial.stat().st_size}"
        )
    partial.replace(destination)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--url",
        default=(
            "https://storage.googleapis.com/adult-gtex/bulk-qtl/v10/"
            "single-tissue-cis-qtl/GTEx_Analysis_v10_eQTL.tar"
        ),
    )
    parser.add_argument("--total-size", type=int, default=2561047718)
    parser.add_argument(
        "--outdir",
        type=Path,
        default=Path("data/external_strengthening/gtex/v10_eqtl_tar"),
    )
    parser.add_argument(
        "--tissue",
        action="append",
        default=[],
        choices=["Colon_Sigmoid", "Colon_Transverse"],
    )
    args = parser.parse_args()
    tissues = args.tissue or ["Colon_Sigmoid", "Colon_Transverse"]
    suffixes = (
        ".allpairs.txt.gz",
        ".eGenes.txt.gz",
        ".signif_pairs.parquet",
        ".SuSiE_summary.parquet",
    )
    args.outdir.mkdir(parents=True, exist_ok=True)

    offset = 0
    long_name: str | None = None
    inventory = []
    header_count = 0
    while offset < args.total_size:
        header = read_exact(args.url, offset, offset + 511)
        parsed = parse_tar_header(header)
        if parsed is None:
            break
        header_count += 1
        if header_count % 100 == 0:
            print(
                f"Scanned {header_count} headers at "
                f"{offset / args.total_size:.1%}",
                flush=True,
            )
        name, size, type_flag = parsed
        data_offset = offset + 512
        next_offset = data_offset + math.ceil(size / 512) * 512
        if type_flag == "L" and size > 0:
            long_name = read_exact(
                args.url, data_offset, data_offset + size - 1
            ).split(b"\0", 1)[0].decode("utf-8", errors="replace")
            offset = next_offset
            continue
        if type_flag in ("x", "g"):
            offset = next_offset
            continue
        effective_name = long_name or name
        long_name = None
        if any(tissue in effective_name for tissue in tissues) and any(
            effective_name.endswith(suffix) for suffix in suffixes
        ):
            destination = args.outdir / Path(effective_name).name
            if not destination.exists() or destination.stat().st_size != size:
                print(
                    f"Extracting {effective_name}: {size / 1024**2:.1f} MiB",
                    flush=True,
                )
                download_range_parallel(
                    args.url,
                    data_offset,
                    size,
                    destination,
                )
            inventory.append(
                {
                    "path": str(destination),
                    "bytes": size,
                    "tar_offset": data_offset,
                    "name": effective_name,
                }
            )
        offset = next_offset
    print(f"Extracted {len(inventory)} members")
    for item in inventory:
        print(f"{item['bytes']:>12,}  {item['path']}")


if __name__ == "__main__":
    main()
