#!/usr/bin/env python3
"""Create a checksum inventory of versioned project data."""

from __future__ import annotations

import csv
import hashlib
from pathlib import Path


ROOTS = (
    Path("data/geo/matrix"),
    Path("data/geo/platforms"),
    Path("data/geo/soft"),
    Path("data/geo/suppl"),
    Path("data/raw_archive"),
    Path("data/annotations"),
)

EXCLUDED_SUFFIXES = (
    ".part",
    ".parts",
    ".incomplete",
    ".corrupt",
    ".tmp",
    ".zero",
)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(4 * 1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def main() -> None:
    output = Path("outputs/data_inventory_v1.tsv")
    output.parent.mkdir(parents=True, exist_ok=True)
    rows = []
    for root in ROOTS:
        if not root.exists():
            continue
        for path in sorted(root.rglob("*")):
            if not path.is_file():
                continue
            if any(part.endswith(".parts") for part in path.parts):
                continue
            if path.name.endswith(EXCLUDED_SUFFIXES):
                continue
            if ".redownload" in path.name:
                continue
            rows.append(
                {
                    "path": str(path).replace("\\", "/"),
                    "bytes": path.stat().st_size,
                    "sha256": sha256(path),
                    "modified_utc": path.stat().st_mtime,
                }
            )

    eqtl = Path(
        "2019-12-11-cis-eQTLsFDR0.05-ProbeLevel-"
        "CohortInfoRemoved-BonferroniAdded.txt.gz"
    )
    if eqtl.exists():
        rows.append(
            {
                "path": eqtl.name,
                "bytes": eqtl.stat().st_size,
                "sha256": sha256(eqtl),
                "modified_utc": eqtl.stat().st_mtime,
            }
        )

    with output.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)

    total_bytes = sum(int(row["bytes"]) for row in rows)
    print(f"Files: {len(rows):,}")
    print(f"Total: {total_bytes / (1024**3):.2f} GiB")
    print(f"Wrote: {output}")


if __name__ == "__main__":
    main()
