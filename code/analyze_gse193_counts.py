#!/usr/bin/env python3
"""Stream GSE193677 counts and evaluate the frozen MTHFD2-ME2 model."""

from __future__ import annotations

import csv
import gzip
import math
import shlex
from pathlib import Path


COUNTS = Path("data/geo/suppl/GSE193677_MSCCR_Biopsy_counts.txt.gz")
SELECTION = Path("outputs/sample_selection/sample_selection_included.tsv")
MAPPING = Path("data/annotations/target_ensembl_mapping.tsv")
OUTDIR = Path("outputs/gse193677")
TARGET_SYMBOLS = {"MTHFD2", "ME2", "PYCR1", "CAT", "SOD2", "GPX4"}


def load_target_ensembl() -> dict[str, str]:
    mapping: dict[str, str] = {}
    with MAPPING.open("r", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            symbol = row["Symbol"]
            for ensembl in row["EnsemblGeneID_mapping_version_20200130"].split("|"):
                if ensembl:
                    mapping[ensembl] = symbol
    return mapping


def auc_score(outcome: list[int], score: list[float]) -> float:
    positives = [value for value, label in zip(score, outcome) if label == 1]
    negatives = [value for value, label in zip(score, outcome) if label == 0]
    wins = 0.0
    for positive in positives:
        for negative in negatives:
            if positive > negative:
                wins += 1.0
            elif positive == negative:
                wins += 0.5
    return wins / (len(positives) * len(negatives))


def main() -> None:
    OUTDIR.mkdir(parents=True, exist_ok=True)
    ensembl_to_symbol = load_target_ensembl()
    if not {"MTHFD2", "ME2"}.issubset(set(ensembl_to_symbol.values())):
        raise RuntimeError(f"Could not map both model genes: {ensembl_to_symbol}")

    with SELECTION.open("r", encoding="utf-8-sig", newline="") as handle:
        selection = {
            row["title"].split(",", 1)[0]: row
            for row in csv.DictReader(handle, delimiter="\t")
            if row["accession"] == "GSE193677"
        }

    with gzip.open(COUNTS, "rt", encoding="utf-8", newline="") as handle:
        header = shlex.split(handle.readline().strip())
        sample_titles = [title.strip('"') for title in header]
        n_samples = len(sample_titles)
        library_sizes = [0.0] * n_samples
        target_counts = {
            symbol: [0.0] * n_samples
            for symbol in ensembl_to_symbol.values()
        }
        genes_scanned = 0
        target_rows = 0
        for line in handle:
            fields = line.split()
            if len(fields) != n_samples + 1:
                raise ValueError(
                    f"Expected {n_samples + 1} fields, found {len(fields)}"
                )
            genes_scanned += 1
            values = fields[1:]
            symbol = ensembl_to_symbol.get(fields[0].strip('"'))
            if symbol is not None:
                target_rows += 1
            for index, value_text in enumerate(values):
                value = float(value_text)
                library_sizes[index] += value
                if symbol is not None:
                    target_counts[symbol][index] += value

    sample_rows = []
    for index, title in enumerate(sample_titles):
        selected = selection.get(title)
        row = {
            "sample_title": title,
            "gsm": selected["gsm"] if selected else "",
            "patient_id": selected["patient_id"] if selected else "",
            "diagnosis": selected["diagnosis"] if selected else "",
            "tissue": selected["tissue"] if selected else "",
            "inflammation": selected["inflammation"] if selected else "",
            "included": selected["included"] if selected else "False",
            "library_size": library_sizes[index],
        }
        for symbol, values in target_counts.items():
            count = values[index]
            row[f"{symbol}_count"] = count
            row[f"{symbol}_log2_cpm"] = (
                math.log2(count / library_sizes[index] * 1_000_000 + 1)
                if library_sizes[index] > 0
                else 0.0
            )
        sample_rows.append(row)

    sample_path = OUTDIR / "GSE193677_sample_target_expression.tsv"
    with sample_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=list(sample_rows[0]),
            delimiter="\t",
        )
        writer.writeheader()
        writer.writerows(sample_rows)

    selected_rows = [row for row in sample_rows if row["included"] == "True"]
    for symbol in {"MTHFD2", "ME2"}:
        values = [float(row[f"{symbol}_log2_cpm"]) for row in selected_rows]
        mean = sum(values) / len(values)
        sd = math.sqrt(sum((value - mean) ** 2 for value in values) / (len(values) - 1))
        for row in selected_rows:
            row[f"{symbol}_z"] = (
                (float(row[f"{symbol}_log2_cpm"]) - mean) / sd if sd > 0 else 0.0
            )

    coefficients = {"intercept": 2.2966827, "MTHFD2": 1.3172027, "ME2": -0.9873072}
    outcome = []
    scores = []
    for row in selected_rows:
        linear_predictor = (
            coefficients["intercept"]
            + coefficients["MTHFD2"] * row["MTHFD2_z"]
            + coefficients["ME2"] * row["ME2_z"]
        )
        row["linear_predictor"] = linear_predictor
        row["probability"] = 1 / (1 + math.exp(-linear_predictor))
        outcome.append(1 if row["diagnosis"] == "UC" else 0)
        scores.append(float(row["probability"]))

    auc = auc_score(outcome, scores)
    prevalence = sum(outcome) / len(outcome)
    brier = sum(
        (probability - label) ** 2
        for probability, label in zip(scores, outcome)
    ) / len(outcome)
    brier_baseline = sum(
        (prevalence - label) ** 2 for label in outcome
    ) / len(outcome)

    import random

    random.seed(20261212)
    bootstrap_auc = []
    cases = [index for index, label in enumerate(outcome) if label == 1]
    controls = [index for index, label in enumerate(outcome) if label == 0]
    for _ in range(2000):
        sampled = random.choices(cases, k=len(cases)) + random.choices(
            controls, k=len(controls)
        )
        bootstrap_auc.append(
            auc_score(
                [outcome[index] for index in sampled],
                [scores[index] for index in sampled],
            )
        )
    bootstrap_auc.sort()
    metrics = {
        "n": len(outcome),
        "cases": len(cases),
        "controls": len(controls),
        "prevalence": prevalence,
        "auc": auc,
        "auc_ci_lower": bootstrap_auc[int(0.025 * len(bootstrap_auc))],
        "auc_ci_upper": bootstrap_auc[int(0.975 * len(bootstrap_auc)) - 1],
        "brier": brier,
        "brier_prevalence_baseline": brier_baseline,
    }
    metrics_path = OUTDIR / "GSE193677_external_metrics.tsv"
    with metrics_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(metrics), delimiter="\t")
        writer.writeheader()
        writer.writerow(metrics)

    prediction_path = OUTDIR / "GSE193677_external_predictions.tsv"
    with prediction_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=[
                "accession",
                "gsm",
                "diagnosis",
                "outcome",
                "MTHFD2_z",
                "ME2_z",
                "linear_predictor",
                "probability",
            ],
            delimiter="\t",
        )
        writer.writeheader()
        for row, label in zip(selected_rows, outcome):
            writer.writerow(
                {
                    "accession": "GSE193677",
                    "gsm": row["gsm"],
                    "diagnosis": row["diagnosis"],
                    "outcome": label,
                    "MTHFD2_z": row["MTHFD2_z"],
                    "ME2_z": row["ME2_z"],
                    "linear_predictor": row["linear_predictor"],
                    "probability": row["probability"],
                }
            )

    print(f"Samples: {n_samples}, genes scanned: {genes_scanned:,}")
    print(f"Target genes found: {sorted(target_counts)}")
    print(metrics)
    print(f"Wrote: {sample_path}")
    print(f"Wrote: {metrics_path}")
    print(f"Wrote: {prediction_path}")


if __name__ == "__main__":
    main()
