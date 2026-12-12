#!/usr/bin/env python3
"""Summarize candidate and negative-control scTenifoldKnk knockouts."""

from __future__ import annotations

import csv
import json
import math
from pathlib import Path
from statistics import median


ROOT = Path("outputs/strengthening/virtual_knockout")
CANDIDATES = ("MTHFD2", "ME2")
CONTROLS = ("RBM47", "KRT19", "PA2G4")
KEY_GENES = ("COX5B", "BTG1", "HLA-E", "PNRC1", "PABPC1", "TMEM66")


def read_results(gene: str) -> list[dict]:
    path = ROOT / f"scTenifoldKnk_{gene}_diffRegulation.tsv"
    with path.open("r", encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    for row in rows:
        for key in ("distance", "Z", "FC", "p.value", "p.adj"):
            row[key] = float(row[key])
        for key in ("directionScore",):
            row[key] = float(row[key]) if row[key] not in ("", "NA") else None
    return rows


def main() -> None:
    data = {
        gene: read_results(gene)
        for gene in (*CANDIDATES, *CONTROLS)
    }
    by_gene = {
        knockout: {row["gene"]: row for row in rows}
        for knockout, rows in data.items()
    }

    overview = []
    for knockout in (*CANDIDATES, *CONTROLS):
        significant = [
            row
            for row in data[knockout]
            if row["p.adj"] < 0.05 and row["gene"] != knockout
        ]
        overview.append(
            {
                "knockout": knockout,
                "role": "candidate" if knockout in CANDIDATES else "control",
                "significant_genes_fdr_0_05": len(significant),
                "max_abs_Z": max(
                    abs(row["Z"])
                    for row in data[knockout]
                    if row["gene"] != knockout
                ),
                "significant_genes": ",".join(
                    row["gene"]
                    for row in sorted(
                        significant, key=lambda row: row["p.adj"]
                    )
                ),
            }
        )

    key_rows = []
    for gene in KEY_GENES:
        candidate_z = {
            knockout: by_gene[knockout][gene]["Z"]
            for knockout in CANDIDATES
        }
        control_z = {
            knockout: by_gene[knockout][gene]["Z"]
            for knockout in CONTROLS
        }
        key_rows.append(
            {
                "downstream_gene": gene,
                "MTHFD2_KO_Z": candidate_z["MTHFD2"],
                "MTHFD2_KO_FDR": by_gene["MTHFD2"][gene]["p.adj"],
                "MTHFD2_KO_direction": by_gene["MTHFD2"][gene]["direction"],
                "ME2_KO_Z": candidate_z["ME2"],
                "ME2_KO_FDR": by_gene["ME2"][gene]["p.adj"],
                "ME2_KO_direction": by_gene["ME2"][gene]["direction"],
                "control_max_abs_Z": max(abs(value) for value in control_z.values()),
                "control_median_Z": median(control_z.values()),
                "candidate_effect_exceeds_all_controls": (
                    abs(candidate_z["MTHFD2"]) > max(abs(value) for value in control_z.values())
                    and abs(candidate_z["ME2"]) > max(abs(value) for value in control_z.values())
                ),
            }
        )

    candidate_specific = []
    for gene in set(by_gene["MTHFD2"]) & set(by_gene["ME2"]):
        if gene in CANDIDATES:
            continue
        candidate_significant = all(
            by_gene[knockout][gene]["p.adj"] < 0.05
            for knockout in CANDIDATES
        )
        control_significant = any(
            by_gene[knockout][gene]["p.adj"] < 0.05
            for knockout in CONTROLS
        )
        if candidate_significant and not control_significant:
            candidate_specific.append(
                {
                    "gene": gene,
                    "MTHFD2_FDR": by_gene["MTHFD2"][gene]["p.adj"],
                    "ME2_FDR": by_gene["ME2"][gene]["p.adj"],
                    "MTHFD2_direction": by_gene["MTHFD2"][gene]["direction"],
                    "ME2_direction": by_gene["ME2"][gene]["direction"],
                    "MTHFD2_Z": by_gene["MTHFD2"][gene]["Z"],
                    "ME2_Z": by_gene["ME2"][gene]["Z"],
                }
            )
    candidate_specific.sort(
        key=lambda row: row["MTHFD2_FDR"] + row["ME2_FDR"]
    )

    with (ROOT / "virtual_knockout_overview.tsv").open(
        "w", encoding="utf-8", newline=""
    ) as handle:
        writer = csv.DictWriter(handle, fieldnames=list(overview[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(overview)
    with (ROOT / "virtual_knockout_key_downstream.tsv").open(
        "w", encoding="utf-8", newline=""
    ) as handle:
        writer = csv.DictWriter(handle, fieldnames=list(key_rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(key_rows)
    with (ROOT / "virtual_knockout_candidate_specific.tsv").open(
        "w", encoding="utf-8", newline=""
    ) as handle:
        fieldnames = [
            "gene",
            "MTHFD2_FDR",
            "ME2_FDR",
            "MTHFD2_direction",
            "ME2_direction",
            "MTHFD2_Z",
            "ME2_Z",
        ]
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(candidate_specific)

    summary = {
        "candidate_knockouts": list(CANDIDATES),
        "negative_control_knockouts": list(CONTROLS),
        "significant_counts": {
            row["knockout"]: row["significant_genes_fdr_0_05"]
            for row in overview
        },
        "candidate_specific_genes": len(candidate_specific),
        "interpretation": (
            "Single-cell network knockouts are hypothesis-generating. "
            "Candidate-specific overlap is descriptive and is not causal evidence."
        ),
    }
    (ROOT / "virtual_knockout_summary.json").write_text(
        json.dumps(summary, indent=2),
        encoding="utf-8",
    )
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
