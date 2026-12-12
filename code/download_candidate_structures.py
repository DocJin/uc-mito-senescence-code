#!/usr/bin/env python3
"""Download experimental and AlphaFold structures for MTHFD2 and ME2."""

from __future__ import annotations

import json
import time
import urllib.error
import urllib.request
from pathlib import Path


OUTDIR = Path("data/external_strengthening/structures")
TARGETS = {
    "MTHFD2": "P13995",
    "ME2": "P23368",
}


def fetch_bytes(url: str, retries: int = 6) -> bytes:
    last_error: Exception | None = None
    for attempt in range(1, retries + 1):
        try:
            request = urllib.request.Request(
                url,
                headers={
                    "User-Agent": "codex-uc-mito-research/1.0",
                    "Accept": "*/*",
                },
            )
            with urllib.request.urlopen(request, timeout=180) as response:
                return response.read()
        except Exception as error:  # noqa: BLE001
            last_error = error
            if attempt < retries:
                time.sleep(2 * attempt)
    raise RuntimeError(f"Failed to fetch {url}: {last_error}")


def fetch_json(url: str) -> dict | list:
    return json.loads(fetch_bytes(url).decode("utf-8"))


def main() -> None:
    pdb_dir = OUTDIR / "pdb"
    alphafold_dir = OUTDIR / "alphafold"
    pdb_dir.mkdir(parents=True, exist_ok=True)
    alphafold_dir.mkdir(parents=True, exist_ok=True)

    inventory: list[dict] = []
    for gene, accession in TARGETS.items():
        uniprot = fetch_json(
            f"https://rest.uniprot.org/uniprotkb/{accession}.json"
        )
        (OUTDIR / f"{gene}_{accession}_uniprot.json").write_text(
            json.dumps(uniprot, indent=2),
            encoding="utf-8",
        )

        pdb_references = [
            reference
            for reference in uniprot.get("uniProtKBCrossReferences", [])
            if reference.get("database") == "PDB"
        ]
        for reference in pdb_references:
            pdb_id = reference["id"].upper()
            destination = pdb_dir / f"{pdb_id}.pdb"
            if not destination.exists():
                try:
                    destination.write_bytes(
                        fetch_bytes(
                            f"https://files.rcsb.org/download/{pdb_id}.pdb"
                        )
                    )
                except RuntimeError as error:
                    if "HTTP Error 404" not in str(error):
                        raise
                    destination = pdb_dir / f"{pdb_id}.cif"
                    if not destination.exists():
                        destination.write_bytes(
                            fetch_bytes(
                                f"https://files.rcsb.org/download/"
                                f"{pdb_id}.cif"
                            )
                        )
            properties = {
                item["key"]: item.get("value", "")
                for item in reference.get("properties", [])
            }
            inventory.append(
                {
                    "gene": gene,
                    "uniprot": accession,
                    "pdb_id": pdb_id,
                    "method": properties.get("Method", ""),
                    "resolution": properties.get("Resolution", ""),
                    "chains": properties.get("Chains", ""),
                    "path": str(destination),
                }
            )

        prediction = fetch_json(
            f"https://alphafold.ebi.ac.uk/api/prediction/{accession}"
        )
        if not prediction:
            raise RuntimeError(f"No AlphaFold prediction for {accession}")
        item = prediction[0]
        pdb_url = item["pdbUrl"]
        cif_url = item.get("cifUrl")
        pae_url = item.get("paeDocUrl") or item.get("paeUrl")
        for url, suffix in (
            (pdb_url, "pdb"),
            (cif_url, "cif"),
            (pae_url, "pae.json"),
        ):
            if not url:
                continue
            destination = alphafold_dir / f"{gene}_{accession}.{suffix}"
            if not destination.exists():
                destination.write_bytes(fetch_bytes(url))
        (alphafold_dir / f"{gene}_{accession}_metadata.json").write_text(
            json.dumps(item, indent=2),
            encoding="utf-8",
        )

    (OUTDIR / "experimental_structure_inventory.json").write_text(
        json.dumps(inventory, indent=2),
        encoding="utf-8",
    )
    print(f"Downloaded {len(inventory)} experimental structures")
    print(f"Wrote AlphaFold models to {alphafold_dir}")


if __name__ == "__main__":
    main()
