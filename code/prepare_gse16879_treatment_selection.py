#!/usr/bin/env python3
"""Select paired pre/post infliximab UC colon samples for treatment analysis."""

from __future__ import annotations

import csv
from pathlib import Path


INPUT = Path("outputs/sample_selection/sample_selection_long.tsv")
OUTPUT = Path("outputs/sample_selection/sample_selection_treatment.tsv")


def main() -> None:
    with INPUT.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fieldnames = reader.fieldnames
        rows = list(reader)

    selected = []
    for row in rows:
        title = row["title"]
        if (
            row["accession"] == "GSE16879"
            and row["diagnosis"] == "UC"
            and row["tissue"].lower() == "colon"
            and ("_beforeT" in title or "_afterT" in title)
        ):
            row = dict(row)
            row["analysis_role"] = "treatment_response"
            row["included"] = "True"
            row["exclusion_reason"] = ""
            row["selection_rule"] = (
                "Paired UC colon biopsies before and after first infliximab"
            )
            selected.append(row)

    if len(selected) != 48:
        raise ValueError(f"Expected 48 paired UC samples, found {len(selected)}")

    with OUTPUT.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=fieldnames,
            delimiter="\t",
        )
        writer.writeheader()
        writer.writerows(selected)
    print(f"Wrote: {OUTPUT} ({len(selected)} samples)")


if __name__ == "__main__":
    main()
