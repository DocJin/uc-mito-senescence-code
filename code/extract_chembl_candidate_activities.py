#!/usr/bin/env python3
"""Extract target-specific ChEMBL activities without downloading the database."""

from __future__ import annotations

import csv
import json
import time
import urllib.request
from pathlib import Path


OUTDIR = Path("data/external_strengthening/drugs/chembl_targeted")
API = "https://www.ebi.ac.uk/chembl/api/data"
TARGETS = {
    "MTHFD2": {"uniprot": "P13995", "chembl": "CHEMBL3621036"},
    "ME2": {"uniprot": "P23368", "chembl": "CHEMBL5291602"},
}


def fetch_json(url: str, retries: int = 6) -> dict:
    last_error: Exception | None = None
    for attempt in range(1, retries + 1):
        try:
            request = urllib.request.Request(
                url,
                headers={
                    "User-Agent": "codex-uc-mito-research/1.0",
                    "Accept": "application/json",
                },
            )
            with urllib.request.urlopen(request, timeout=180) as response:
                return json.loads(response.read().decode("utf-8"))
        except Exception as error:  # noqa: BLE001
            last_error = error
            if attempt < retries:
                time.sleep(2 * attempt)
    raise RuntimeError(f"Failed to fetch {url}: {last_error}")


def fetch_all_activities(target_chembl_id: str) -> list[dict]:
    activities: list[dict] = []
    offset = 0
    while True:
        url = (
            f"{API}/activity.json?target_chembl_id={target_chembl_id}"
            f"&limit=1000&offset={offset}"
        )
        payload = fetch_json(url)
        page = payload.get("activities", [])
        activities.extend(page)
        page_meta = payload.get("page_meta", {})
        next_url = page_meta.get("next")
        if not next_url or not page:
            break
        offset += len(page)
    return activities


def main() -> None:
    OUTDIR.mkdir(parents=True, exist_ok=True)
    all_rows: list[dict] = []
    molecule_ids: set[str] = set()
    target_metadata = {}
    for gene, target in TARGETS.items():
        target_url = f"{API}/target/{target['chembl']}.json"
        details = fetch_json(target_url)
        target_metadata[gene] = details
        activities = fetch_all_activities(target["chembl"])
        print(f"{gene}: {len(activities)} activities")
        for activity in activities:
            molecule_id = activity.get("molecule_chembl_id")
            if molecule_id:
                molecule_ids.add(molecule_id)
            all_rows.append(
                {
                    "gene": gene,
                    "target_chembl_id": target["chembl"],
                    "molecule_chembl_id": molecule_id or "",
                    "molecule_pref_name": activity.get(
                        "molecule_pref_name"
                    )
                    or "",
                    "standard_type": activity.get("standard_type") or "",
                    "standard_relation": activity.get("standard_relation")
                    or "",
                    "standard_value": activity.get("standard_value") or "",
                    "standard_units": activity.get("standard_units") or "",
                    "pchembl_value": activity.get("pchembl_value") or "",
                    "assay_description": activity.get("assay_description")
                    or "",
                    "assay_type": activity.get("assay_type") or "",
                    "document_chembl_id": activity.get(
                        "document_chembl_id"
                    )
                    or "",
                    "document_year": activity.get("document_year") or "",
                    "document_journal": activity.get("document_journal")
                    or "",
                    "canonical_smiles": activity.get("canonical_smiles")
                    or "",
                    "activity_comment": activity.get("activity_comment")
                    or "",
                }
            )

    all_rows.sort(
        key=lambda row: (
            row["gene"],
            -float(row["pchembl_value"] or 0),
            float(row["standard_value"] or "inf"),
        )
    )
    output = OUTDIR / "candidate_target_activity_summary.tsv"
    with output.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=list(all_rows[0]),
            delimiter="\t",
        )
        writer.writeheader()
        writer.writerows(all_rows)

    molecules = {}
    for index, molecule_id in enumerate(sorted(molecule_ids), start=1):
        molecules[molecule_id] = fetch_json(
            f"{API}/molecule/{molecule_id}.json"
        )
        if index % 25 == 0:
            print(f"Fetched {index}/{len(molecule_ids)} molecules")
        time.sleep(0.15)
    (OUTDIR / "candidate_molecules.json").write_text(
        json.dumps(molecules, indent=2),
        encoding="utf-8",
    )
    (OUTDIR / "candidate_target_metadata.json").write_text(
        json.dumps(target_metadata, indent=2),
        encoding="utf-8",
    )
    print(f"Wrote {len(all_rows)} activities and {len(molecules)} molecules")


if __name__ == "__main__":
    main()
