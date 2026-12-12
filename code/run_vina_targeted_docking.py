#!/usr/bin/env python3
"""Run a small mechanism-focused AutoDock Vina docking panel."""

from __future__ import annotations

import csv
import json
import os
import re
import subprocess
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path


BASE = Path("data/external_strengthening/structures/docking")
RECEPTOR_DIR = BASE / "receptors"
OUTDIR = Path("outputs/strengthening/docking")
VINA = Path(
    "data/external_strengthening/software/vina_1.2.7_win.exe"
)
MEEKO = Path(
    "C:/Users/jinsh/AppData/Local/Programs/Python/Python315/"
    "Scripts/mk_prepare_receptor.exe"
)
TARGETS = ("MTHFD2", "ME2")


def prepare_receptor(target: str, settings: dict) -> Path:
    output = RECEPTOR_DIR / f"{target}_receptor.pdbqt"
    if output.exists() and output.stat().st_size > 0:
        return output
    center = settings["box_center"]
    size = settings["box_size"]
    command = [
        str(MEEKO),
        "--read_pdb",
        settings["receptor_pdb"],
        "-o",
        str(RECEPTOR_DIR / f"{target}_receptor"),
        "-p",
        "-v",
        "--box_center",
        *[str(value) for value in center],
        "--box_size",
        *[str(value) for value in size],
        "--allow_bad_res",
        "--default_altloc",
        "A",
    ]
    environment = os.environ.copy()
    stub_dir = str(Path(__file__).resolve().parents[1] / "software_stubs")
    environment["PYTHONPATH"] = os.pathsep.join(
        [stub_dir, environment.get("PYTHONPATH", "")]
    )
    result = subprocess.run(
        command,
        capture_output=True,
        text=True,
        timeout=600,
        check=False,
        env=environment,
    )
    (RECEPTOR_DIR / f"{target}_meeko.log").write_text(
        result.stdout + "\n" + result.stderr,
        encoding="utf-8",
    )
    if result.returncode != 0 or not output.exists():
        raise RuntimeError(
            f"Receptor preparation failed for {target}: {result.stderr}"
        )
    return output


def applicable(ligand: dict, target: str) -> bool:
    labels = ligand["target_gene"].split("+")
    return target in labels


def run_docking(
    target: str,
    settings: dict,
    receptor: Path,
    ligand: dict,
) -> dict:
    safe_id = Path(ligand["pdbqt"]).stem
    output = OUTDIR / f"{target}_{safe_id}_out.pdbqt"
    log = OUTDIR / f"{target}_{safe_id}.log"
    center = settings["box_center"]
    size = settings["box_size"]
    command = [
        str(VINA),
        "--receptor",
        str(receptor),
        "--ligand",
        ligand["pdbqt"],
        "--center_x",
        str(center[0]),
        "--center_y",
        str(center[1]),
        "--center_z",
        str(center[2]),
        "--size_x",
        str(size[0]),
        "--size_y",
        str(size[1]),
        "--size_z",
        str(size[2]),
        "--cpu",
        "4",
        "--exhaustiveness",
        "8",
        "--num_modes",
        "5",
        "--seed",
        "20261212",
        "--out",
        str(output),
    ]
    result = subprocess.run(
        command,
        capture_output=True,
        text=True,
        timeout=1800,
        check=False,
    )
    log.write_text(result.stdout + "\n" + result.stderr, encoding="utf-8")
    affinities = re.findall(
        r"^\s*1\s+(-?\d+(?:\.\d+)?)",
        result.stdout,
        flags=re.MULTILINE,
    )
    return {
        "target": target,
        "source": ligand["source"],
        "source_id": ligand["source_id"],
        "name": ligand["name"],
        "target_annotation": ligand["target_gene"],
        "evidence": ligand["evidence"],
        "vina_affinity_kcal_mol": float(affinities[0]) if affinities else None,
        "return_code": result.returncode,
        "output_pose": str(output) if output.exists() else "",
        "log": str(log),
    }


def main() -> None:
    OUTDIR.mkdir(parents=True, exist_ok=True)
    with (BASE / "prepared_ligands_manifest.tsv").open(
        "r", encoding="utf-8", newline=""
    ) as handle:
        ligands = list(csv.DictReader(handle, delimiter="\t"))
    settings = {
        target: json.loads(
            (RECEPTOR_DIR / f"{target}_box.json").read_text(encoding="utf-8")
        )
        for target in TARGETS
    }
    receptors = {
        target: prepare_receptor(target, settings[target])
        for target in TARGETS
    }
    jobs = [
        (target, ligand)
        for target in TARGETS
        for ligand in ligands
        if applicable(ligand, target)
    ]
    results = []
    with ThreadPoolExecutor(max_workers=3) as executor:
        futures = {
            executor.submit(
                run_docking,
                target,
                settings[target],
                receptors[target],
                ligand,
            ): (target, ligand)
            for target, ligand in jobs
        }
        for future in as_completed(futures):
            target, ligand = futures[future]
            try:
                result = future.result()
                results.append(result)
                print(
                    f"{target} {ligand['name']}: "
                    f"{result['vina_affinity_kcal_mol']} kcal/mol"
                )
            except Exception as error:  # noqa: BLE001
                results.append(
                    {
                        "target": target,
                        "source": ligand["source"],
                        "source_id": ligand["source_id"],
                        "name": ligand["name"],
                        "target_annotation": ligand["target_gene"],
                        "evidence": ligand["evidence"],
                        "vina_affinity_kcal_mol": None,
                        "return_code": -1,
                        "output_pose": "",
                        "log": str(error),
                    }
                )
    results.sort(
        key=lambda row: (
            row["target"],
            row["vina_affinity_kcal_mol"]
            if row["vina_affinity_kcal_mol"] is not None
            else 999,
        )
    )
    with (OUTDIR / "vina_docking_results.tsv").open(
        "w", encoding="utf-8", newline=""
    ) as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=list(results[0]),
            delimiter="\t",
        )
        writer.writeheader()
        writer.writerows(results)
    print(f"Wrote {len(results)} docking results")


if __name__ == "__main__":
    main()
