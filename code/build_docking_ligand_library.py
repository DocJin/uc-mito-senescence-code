#!/usr/bin/env python3
"""Build a small, traceable ligand library for candidate-structure docking."""

from __future__ import annotations

import csv
import json
import time
import urllib.parse
import urllib.request
from pathlib import Path


ACTIVITY_PATH = Path(
    "data/external_strengthening/drugs/chembl_targeted/"
    "candidate_target_activity_summary.tsv"
)
L1000_PATH = Path("outputs/strengthening/L1000CDS2_compound_summary.tsv")
OUTDIR = Path("data/external_strengthening/structures/docking")


def fetch_json(url: str, retries: int = 5) -> dict:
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
            with urllib.request.urlopen(request, timeout=120) as response:
                return json.loads(response.read().decode("utf-8"))
        except Exception as error:  # noqa: BLE001
            last_error = error
            if attempt < retries:
                time.sleep(2 * attempt)
    raise RuntimeError(f"Failed to fetch {url}: {last_error}")


def read_tsv(path: Path) -> list[dict]:
    with path.open("r", encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def top_chembl(rows: list[dict], gene: str, limit: int = 6) -> list[dict]:
    selected = []
    seen = set()
    ordered = sorted(
        (row for row in rows if row["gene"] == gene),
        key=lambda row: -float(row["pchembl_value"] or 0),
    )
    for row in ordered:
        molecule_id = row["molecule_chembl_id"]
        if molecule_id in seen or not row["canonical_smiles"]:
            continue
        seen.add(molecule_id)
        selected.append(
            {
                "target_gene": gene,
                "source": "ChEMBL activity",
                "source_id": molecule_id,
                "name": row["molecule_pref_name"] or molecule_id,
                "smiles": row["canonical_smiles"],
                "evidence": (
                    f"{row['standard_type']}={row['standard_value']} "
                    f"{row['standard_units']}; pChEMBL={row['pchembl_value']}"
                ),
            }
        )
        if len(selected) >= limit:
            break
    return selected


def main() -> None:
    OUTDIR.mkdir(parents=True, exist_ok=True)
    activities = read_tsv(ACTIVITY_PATH)
    l1000 = read_tsv(L1000_PATH)
    ligands = top_chembl(activities, "MTHFD2") + top_chembl(activities, "ME2")

    cache: dict[str, str] = {}
    cids = []
    for row in l1000:
        cid = row["pubchem_ids"].split()[0] if row["pubchem_ids"] else ""
        if cid and cid not in cids:
            cids.append(cid)
        if len(cids) >= 10:
            break
    if cids:
        cid_text = ",".join(cids)
        query = urllib.parse.urlencode(
            {
                "property": "CanonicalSMILES,IsomericSMILES",
            }
        )
        url = (
            "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/"
            f"{cid_text}/property/CanonicalSMILES,IsomericSMILES/JSON"
        )
        payload = fetch_json(url)
        for property_row in payload["PropertyTable"]["Properties"]:
            cid = str(property_row["CID"])
            cache[cid] = (
                property_row.get("SMILES")
                or property_row.get("IsomericSMILES")
                or property_row.get("CanonicalSMILES")
                or ""
            )

    for row in l1000:
        cid = row["pubchem_ids"].split()[0] if row["pubchem_ids"] else ""
        if cid not in cache or not cache[cid]:
            continue
        ligands.append(
            {
                "target_gene": "MTHFD2+ME2",
                "source": "L1000CDS2 reversal",
                "source_id": cid,
                "name": row["compound"],
                "smiles": cache[cid],
                "evidence": (
                    f"max reversal score={row['max_score']}; "
                    f"signatures={row['signature_hits']}; "
                    f"cell lines={row['cell_lines']}"
                ),
            }
        )

    control_map = {
        "MTHFD2": ("KUK", "6S4A co-crystal TH9028"),
        "ME2": ("JBR", "7XDF co-crystal allosteric inhibitor"),
    }
    for gene, (ligand_id, description) in control_map.items():
        payload = fetch_json(
            f"https://data.rcsb.org/rest/v1/core/chemcomp/{ligand_id}"
        )
        descriptors = payload["rcsb_chem_comp_descriptor"]
        smiles = (
            descriptors.get("SMILES_stereo")
            or descriptors.get("SMILES")
            or descriptors.get("SMILES_stereo")
        )
        if smiles:
            ligands.append(
                {
                    "target_gene": gene,
                    "source": "PDB positive control",
                    "source_id": ligand_id,
                    "name": ligand_id,
                    "smiles": smiles,
                    "evidence": description,
                }
            )

    output = OUTDIR / "targeted_docking_ligands.tsv"
    with output.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=[
                "target_gene",
                "source",
                "source_id",
                "name",
                "smiles",
                "evidence",
            ],
            delimiter="\t",
        )
        writer.writeheader()
        writer.writerows(ligands)
    print(f"Wrote {len(ligands)} ligands to {output}")


if __name__ == "__main__":
    main()
