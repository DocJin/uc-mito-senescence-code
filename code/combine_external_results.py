#!/usr/bin/env python3
"""Combine fixed-model validation outputs across all external cohorts."""

from __future__ import annotations

import csv
from pathlib import Path


OUTDIR = Path("outputs/model_validation")
GSE193_DIR = Path("outputs/gse193677")


def read_tsv(path: Path) -> tuple[list[str], list[dict[str, str]]]:
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        rows = list(reader)
        return list(reader.fieldnames or []), rows


def write_tsv(path: Path, fields: list[str], rows: list[dict[str, str]]) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=fields,
            delimiter="\t",
            extrasaction="ignore",
        )
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    prediction_rows = []
    for path in (
        GSE193_DIR / "GSE193677_external_predictions.tsv",
        OUTDIR / "external_predictions.tsv",
    ):
        _, rows = read_tsv(path)
        prediction_rows.extend(rows)
    prediction_fields = list(prediction_rows[0])
    write_tsv(
        OUTDIR / "external_predictions_all.tsv",
        prediction_fields,
        prediction_rows,
    )

    _, regular_metrics = read_tsv(
        OUTDIR / "external_validation_metrics.tsv"
    )
    _, gse193_metrics = read_tsv(
        GSE193_DIR / "GSE193677_external_metrics.tsv"
    )
    _, calibration = read_tsv(
        OUTDIR / "external_calibration.tsv"
    )
    calibration_by_accession = {
        row["accession"]: row for row in calibration
    }
    metric_fields = [
        "accession",
        "n",
        "cases",
        "controls",
        "prevalence",
        "auc",
        "auc_ci_lower",
        "auc_ci_upper",
        "brier",
        "brier_prevalence_baseline",
        "calibration_intercept",
        "calibration_slope",
        "lambda",
    ]
    metric_rows = regular_metrics
    for row in gse193_metrics:
        accession = "GSE193677"
        calibration_row = calibration_by_accession.get(accession, {})
        metric_rows.append(
            {
                **row,
                "accession": accession,
                "calibration_intercept": calibration_row.get(
                    "calibration_intercept",
                    "",
                ),
                "calibration_slope": calibration_row.get(
                    "calibration_slope",
                    "",
                ),
                "lambda": "",
            }
        )
    write_tsv(
        OUTDIR / "external_validation_metrics_all.tsv",
        metric_fields,
        metric_rows,
    )
    print(f"Predictions: {len(prediction_rows):,}")
    print(f"External cohorts: {len(metric_rows)}")


if __name__ == "__main__":
    main()
