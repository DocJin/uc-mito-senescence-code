#!/usr/bin/env python3
"""Create compact summary tables for the targeted strengthening analyses."""

from __future__ import annotations

import csv
import math
from pathlib import Path


BASE = Path("outputs/strengthening")
NEGATIVE = BASE / "L1000CDS2_negative_controls.tsv"


def read_tsv(path: Path) -> list[dict]:
    with path.open("r", encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict]) -> None:
    fieldnames = sorted({key for row in rows for key in row})
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=fieldnames,
            delimiter="\t",
        )
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    mr = read_tsv(BASE / "cis_MR_GTEx_colon_FinnGen_UC.tsv")
    mr_sensitivity = read_tsv(
        BASE / "cis_MR_cross_dataset_sensitivity.tsv"
    )
    mr_combined = []
    for row in [*mr, *mr_sensitivity]:
        if row.get("status") not in (None, "", "ok"):
            continue
        ratio = float(row["wald_ratio_log_or_per_sd"])
        ratio_se = float(row["wald_ratio_se"])
        mr_combined.append(
            {
                **row,
                "odds_ratio_per_sd_expression": math.exp(ratio),
                "odds_ratio_ci_lower": math.exp(ratio - 1.96 * ratio_se),
                "odds_ratio_ci_upper": math.exp(ratio + 1.96 * ratio_se),
            }
        )
    write_tsv(BASE / "cis_MR_summary_with_OR.tsv", mr_combined)

    hits = read_tsv(BASE / "L1000CDS2_hits_long.tsv")
    controls = read_tsv(BASE / "L1000CDS2_negative_controls.tsv")
    control_scores = [float(row["max_score"]) for row in controls]
    signature_summary = []
    for signature in ("UC_meta_top150", "UC_meta_top75"):
        scores = [
            float(row["score"])
            for row in hits
            if row["signature"] == signature
        ]
        observed = max(scores)
        empirical_p = (
            1 + sum(value >= observed for value in control_scores)
        ) / (1 + len(control_scores))
        signature_summary.append(
            {
                "signature": signature,
                "observed_max_score": observed,
                "random_control_max_median": sorted(control_scores)[
                    len(control_scores) // 2
                ],
                "random_control_max_range": (
                    f"{min(control_scores):.4f}-{max(control_scores):.4f}"
                ),
                "empirical_p": empirical_p,
            }
        )
    write_tsv(BASE / "L1000CDS2_specificity_summary.tsv", signature_summary)

    primary_by_cid = {}
    for row in hits:
        if row["signature"] not in ("UC_meta_top150", "UC_meta_top75"):
            continue
        cid = row["pubchem_id"]
        key = cid or row["pert_id"]
        current = primary_by_cid.setdefault(
            key,
            {
                "compound": row["pert_desc"],
                "l1000_max_score": 0.0,
                "l1000_signature_hits": set(),
                "l1000_cell_lines": set(),
            },
        )
        current["l1000_max_score"] = max(
            current["l1000_max_score"],
            float(row["score"]),
        )
        current["l1000_signature_hits"].add(row["signature"])
        current["l1000_cell_lines"].add(row["cell_id"])
    docking = read_tsv(BASE / "docking/vina_docking_results.tsv")
    docking_by_id = {}
    for row in docking:
        if row["target_annotation"] != "MTHFD2+ME2":
            continue
        docking_by_id.setdefault(row["source_id"], {})[row["target"]] = row[
            "vina_affinity_kcal_mol"
        ]
    convergence = []
    for cid, l1000 in primary_by_cid.items():
        target_scores = docking_by_id.get(cid, {})
        convergence.append(
            {
                "compound": l1000["compound"],
                "pubchem_cid": cid,
                "l1000_max_score": l1000["l1000_max_score"],
                "l1000_signature_hits": len(l1000["l1000_signature_hits"]),
                "l1000_cell_lines": len(l1000["l1000_cell_lines"]),
                "MTHFD2_vina_kcal_mol": target_scores.get("MTHFD2", ""),
                "ME2_vina_kcal_mol": target_scores.get("ME2", ""),
            }
        )
    convergence.sort(
        key=lambda row: (
            -(row["l1000_max_score"]),
            float(row["MTHFD2_vina_kcal_mol"] or 999),
        )
    )
    write_tsv(BASE / "L1000_docking_convergence.tsv", convergence)
    print(f"Wrote {len(mr_combined)} MR, {len(signature_summary)} L1000, "
          f"{len(convergence)} convergence rows")


if __name__ == "__main__":
    main()
