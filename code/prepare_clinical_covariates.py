#!/usr/bin/env python3
"""Extract selected clinical covariates from the GEO sample inventory."""

from __future__ import annotations

import csv
import json
from pathlib import Path


OUTDIR = Path("outputs/clinical_covariates")
SELECTION = Path("outputs/sample_selection/sample_selection_included.tsv")

FIELDS = {
    "GSE38713": (
        "gender",
        "age (years)",
        "evolution time (years)",
        "disease extension",
        "treatment",
    ),
    "GSE193677": (
        "study_eligibility_age_at_endo",
        "demographics_gender",
        "regionre",
        "typere",
        "ibdmesuc_mayo_score",
        "ibd_endoseverity_4levels",
        "ibd_clinicianmeasure_inactive_active",
        "crp_jjmgl_log2",
        "log2_fecalcalpro_mgperg",
        "nancyindex",
        "ghas_sum7",
        "ibdsescd_totalsescd",
        "endoremiss",
        "historemiss",
    ),
}


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def main() -> None:
    OUTDIR.mkdir(parents=True, exist_ok=True)
    selection = {
        row["gsm"]: row
        for row in read_tsv(SELECTION)
        if row["accession"] in FIELDS
    }

    for accession, fields in FIELDS.items():
        inventory_path = Path(
            f"outputs/geo_inventory/geo_sample_inventory_{accession}.tsv"
        )
        output_rows = []
        for row in read_tsv(inventory_path):
            if row["gsm"] not in selection:
                continue
            metadata = json.loads(row["metadata_json"])
            output_rows.append(
                {
                    "accession": accession,
                    "gsm": row["gsm"],
                    "patient_id": row["patient_id"],
                    "diagnosis": selection[row["gsm"]]["diagnosis"],
                    "inflammation": row.get("inflammation", ""),
                    **{
                        field: metadata.get(field, "")
                        for field in fields
                    },
                }
            )

        output_path = OUTDIR / f"{accession}_clinical_covariates.tsv"
        with output_path.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(
                handle,
                fieldnames=list(output_rows[0]),
                delimiter="\t",
            )
            writer.writeheader()
            writer.writerows(output_rows)
        print(f"Wrote: {output_path} ({len(output_rows)} samples)")


if __name__ == "__main__":
    main()
