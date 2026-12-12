#!/usr/bin/env python3
"""Fill missing ranged chunks with independent IPv4 curl processes."""

from __future__ import annotations

import csv
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path


IPS = ("130.14.250.13", "130.14.250.31")


def main() -> None:
    if len(sys.argv) != 2:
        raise SystemExit("Usage: fill_missing_with_curl.py <manifest>")
    manifest = Path(sys.argv[1])
    chunk_size = 4 * 1024 * 1024
    tasks = []

    with manifest.open("r", encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            url = row["url"]
            destination = Path(row["path"])
            expected_size = int(row["expected_size"])
            if destination.exists() and destination.stat().st_size == expected_size:
                continue
            parts = destination.parent / f".{destination.name}.parts"
            parts.mkdir(parents=True, exist_ok=True)
            for index, start in enumerate(range(0, expected_size, chunk_size)):
                end = min(start + chunk_size - 1, expected_size - 1)
                expected = end - start + 1
                chunk = parts / f"{index:05d}.part"
                if chunk.exists() and chunk.stat().st_size == expected:
                    continue
                tasks.append((url, chunk, start, end, expected, index))

    print(f"Missing chunks: {len(tasks)}")

    def fetch(task: tuple[str, Path, int, int, int, int]) -> None:
        url, chunk, start, end, expected, index = task
        temporary = chunk.with_name(chunk.name + ".downloading")
        ip = IPS[index % len(IPS)]
        command = [
            "curl.exe",
            "--ssl-no-revoke",
            "-4",
            "--resolve",
            f"ftp.ncbi.nlm.nih.gov:443:{ip}",
            "--fail",
            "--silent",
            "--show-error",
            "--retry",
            "5",
            "--retry-all-errors",
            "--retry-delay",
            "2",
            "--range",
            f"{start}-{end}",
            "--max-time",
            "300",
            "-o",
            str(temporary),
            url,
        ]
        try:
            subprocess.run(command, check=True)
            if temporary.stat().st_size != expected:
                raise RuntimeError(
                    f"{chunk.name}: expected {expected}, got {temporary.stat().st_size}"
                )
            os.replace(temporary, chunk)
        finally:
            if temporary.exists():
                temporary.unlink()

    failures = []
    with ThreadPoolExecutor(max_workers=12) as executor:
        futures = {executor.submit(fetch, task): task for task in tasks}
        for future in as_completed(futures):
            task = futures[future]
            try:
                future.result()
                print(f"DONE {task[1]}")
            except Exception as error:  # noqa: BLE001
                print(f"FAIL {task[1]}: {error}", file=sys.stderr)
                failures.append(str(error))

    if failures:
        raise SystemExit(f"{len(failures)} chunk(s) failed")


if __name__ == "__main__":
    main()
