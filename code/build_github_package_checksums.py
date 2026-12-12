#!/usr/bin/env python3
"""Create a SHA-256 manifest for the GitHub publication package."""

from __future__ import annotations

import hashlib
from pathlib import Path


def main() -> None:
    package = Path("github_package").resolve()
    output = package / "CHECKSUMS.sha256"
    rows = []
    for path in sorted(package.rglob("*")):
        if (
            not path.is_file()
            or path == output
            or ".git" in path.relative_to(package).parts
        ):
            continue
        digest = hashlib.sha256()
        with path.open("rb") as handle:
            for block in iter(lambda: handle.read(4 * 1024 * 1024), b""):
                digest.update(block)
        rows.append(f"{digest.hexdigest()}  {path.relative_to(package).as_posix()}")
    output.write_text("\n".join(rows) + "\n", encoding="utf-8")
    print(f"Wrote checksums for {len(rows)} files")


if __name__ == "__main__":
    main()
