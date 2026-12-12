#!/usr/bin/env python3
"""Prepare candidate receptor and ligand files for AutoDock Vina."""

from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import AllChem


BASE = Path("data/external_strengthening/structures")
OUTDIR = BASE / "docking"
RECEPTOR_DIR = OUTDIR / "receptors"
LIGAND_DIR = OUTDIR / "ligands"
STUB_DIR = Path(__file__).resolve().parents[1] / "software_stubs"
if str(STUB_DIR) not in sys.path:
    sys.path.insert(0, str(STUB_DIR))
TARGETS = {
    "MTHFD2": {
        "pdb": "6S4A",
        "ligand_resname": "KUK",
        "chain": "A",
        "center": (-53.456, 32.9555, -5.13),
        "size": (24.0, 24.0, 24.0),
    },
    "ME2": {
        "pdb": "7XDF",
        "ligand_resname": "JBR",
        "chain": "A",
        "center": (146.075, 157.7085, 180.81),
        "size": (24.0, 24.0, 24.0),
    },
}


def extract_receptor(pdb_path: Path, chain: str, destination: Path) -> None:
    lines = []
    for line in pdb_path.read_text(encoding="utf-8").splitlines():
        if line.startswith("ATOM"):
            atom_chain = line[21]
            altloc = line[16]
            if atom_chain == chain and altloc in (" ", "A"):
                lines.append(line)
    if not lines:
        raise ValueError(f"No receptor atoms extracted from {pdb_path}")
    lines.extend(["TER", "END"])
    destination.write_text("\n".join(lines) + "\n", encoding="utf-8")


def smiles_to_pdbqt(smiles: str, destination: Path, seed: int) -> None:
    from meeko import MoleculePreparation, PDBQTWriterLegacy

    molecule = Chem.MolFromSmiles(smiles)
    if molecule is None:
        raise ValueError(f"Invalid SMILES: {smiles}")
    fragments = Chem.GetMolFrags(molecule, asMols=True, sanitizeFrags=True)
    if len(fragments) > 1:
        molecule = max(
            fragments,
            key=lambda fragment: fragment.GetNumHeavyAtoms(),
        )
    molecule = Chem.AddHs(molecule)
    parameters = AllChem.ETKDGv3()
    parameters.randomSeed = seed
    status = AllChem.EmbedMolecule(molecule, parameters)
    if status != 0:
        raise ValueError(f"3D embedding failed for {smiles}")
    try:
        AllChem.MMFFOptimizeMolecule(molecule, maxIters=500)
    except Exception:
        pass
    preparator = MoleculePreparation()
    setups = preparator.prepare(molecule)
    if not setups:
        raise ValueError(f"Meeko could not prepare {smiles}")
    pdbqt, success, error = PDBQTWriterLegacy.write_string(setups[0])
    if not success:
        raise ValueError(f"PDBQT writing failed: {error}")
    destination.write_text(pdbqt, encoding="utf-8")


def main() -> None:
    RECEPTOR_DIR.mkdir(parents=True, exist_ok=True)
    LIGAND_DIR.mkdir(parents=True, exist_ok=True)
    for target, settings in TARGETS.items():
        source = BASE / "pdb" / f"{settings['pdb']}.pdb"
        receptor = RECEPTOR_DIR / f"{target}_{settings['pdb']}_receptor.pdb"
        extract_receptor(source, settings["chain"], receptor)
        config = {
            "target": target,
            "pdb": settings["pdb"],
            "receptor_pdb": str(receptor),
            "box_center": settings["center"],
            "box_size": settings["size"],
        }
        (RECEPTOR_DIR / f"{target}_box.json").write_text(
            json.dumps(config, indent=2),
            encoding="utf-8",
        )

    with (OUTDIR / "targeted_docking_ligands.tsv").open(
        "r", encoding="utf-8", newline=""
    ) as handle:
        ligands = list(csv.DictReader(handle, delimiter="\t"))
    manifest = []
    for index, ligand in enumerate(ligands, start=1):
        safe_id = "".join(
            character if character.isalnum() or character in "-_." else "_"
            for character in ligand["source_id"]
        )
        destination = LIGAND_DIR / f"{safe_id}.pdbqt"
        smiles_to_pdbqt(
            ligand["smiles"],
            destination,
            seed=20261212 + index,
        )
        manifest.append({**ligand, "pdbqt": str(destination)})
    (OUTDIR / "prepared_ligands_manifest.tsv").write_text(
        "\n".join(
            [
                "\t".join(
                    [
                        "target_gene",
                        "source",
                        "source_id",
                        "name",
                        "evidence",
                        "pdbqt",
                    ]
                ),
                *[
                    "\t".join(
                        [
                            row["target_gene"],
                            row["source"],
                            row["source_id"],
                            row["name"],
                            row["evidence"],
                            row["pdbqt"],
                        ]
                    )
                    for row in manifest
                ],
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    print(f"Prepared {len(manifest)} ligands")


if __name__ == "__main__":
    main()
