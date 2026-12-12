#!/usr/bin/env python3
"""Query L1000CDS2 with compact UC-derived signatures."""

from __future__ import annotations

import csv
import json
import math
import time
import urllib.request
from collections import Counter, defaultdict
from pathlib import Path


META_PATH = Path("outputs/discovery/discovery_meta_analysis.tsv")
CANDIDATE_PATH = Path("outputs/discovery/candidate_meta_results.tsv")
OUTDIR = Path("outputs/strengthening")
CACHE_DIR = Path("data/external_strengthening/drugs/l1000cds2")
ENDPOINT = "https://maayanlab.cloud/L1000CDS2/query2"


def post_signature(up_genes: list[str], down_genes: list[str]) -> dict:
    payload = {
        "data": {
            "upGenes": up_genes,
            "dnGenes": down_genes,
        },
        "config": {
            "aggravate": False,
            "share": False,
            "combination": False,
            "db-version": "cpcd-gse70138-v1.0",
            "includeLessSignificant": False,
            "searchMethod": "geneSet",
        },
    }
    data = json.dumps(payload).encode("utf-8")
    last_error: Exception | None = None
    for attempt in range(1, 6):
        try:
            request = urllib.request.Request(
                ENDPOINT,
                data=data,
                method="POST",
                headers={
                    "Content-Type": "application/json",
                    "User-Agent": "codex-uc-mito-research/1.0",
                },
            )
            with urllib.request.urlopen(request, timeout=180) as response:
                return json.loads(response.read().decode("utf-8"))
        except Exception as error:  # noqa: BLE001
            last_error = error
            if attempt < 5:
                time.sleep(3 * attempt)
    raise RuntimeError(f"L1000CDS2 query failed: {last_error}")


def read_meta() -> list[dict]:
    with META_PATH.open("r", encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def read_candidates() -> list[dict]:
    with CANDIDATE_PATH.open("r", encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def ranked_symbols(
    rows: list[dict],
    direction: int,
    limit: int,
    require_fdr: bool = True,
) -> list[str]:
    selected = []
    for row in rows:
        effect = float(row["meta_logFC"])
        fdr = float(row["fdr"])
        if direction * effect <= 0:
            continue
        if require_fdr and fdr >= 0.05:
            continue
        selected.append(
            (
                abs(effect) * -math.log10(max(fdr, 1e-300)),
                row["gene"],
                effect,
                fdr,
            )
        )
    selected.sort(reverse=True)
    return [item[1] for item in selected[:limit]]


def main() -> None:
    OUTDIR.mkdir(parents=True, exist_ok=True)
    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    meta_rows = read_meta()
    candidates = read_candidates()

    signatures = {
        "UC_meta_top150": {
            "up": ranked_symbols(meta_rows, 1, 150),
            "down": ranked_symbols(meta_rows, -1, 150),
        },
        "UC_meta_top75": {
            "up": ranked_symbols(meta_rows, 1, 75),
            "down": ranked_symbols(meta_rows, -1, 75),
        },
        "MSR_candidate_top20": {
            "up": ranked_symbols(candidates, 1, 20),
            "down": ranked_symbols(candidates, -1, 20),
        },
        "MSR_DEG_core": {
            "up": ["MTHFD2", "UCP2", "SOD2"],
            "down": ["ME2", "CAT", "COX5B", "PINK1", "NBR1"],
        },
    }

    all_hits: list[dict] = []
    signature_inventory: list[dict] = []
    for name, signature in signatures.items():
        cache_path = CACHE_DIR / f"{name}.json"
        if cache_path.exists():
            response = json.loads(cache_path.read_text(encoding="utf-8"))
        else:
            response = post_signature(signature["up"], signature["down"])
            cache_path.write_text(
                json.dumps(response, indent=2),
                encoding="utf-8",
            )
        hits = response.get("topMeta", [])
        signature_inventory.append(
            {
                "signature": name,
                "up_genes": len(signature["up"]),
                "down_genes": len(signature["down"]),
                "returned_hits": len(hits),
                "share_id": response.get("shareId", ""),
            }
        )
        for hit in hits:
            all_hits.append({"signature": name, **hit})
        print(f"{name}: {len(signature['up'])} up, {len(signature['down'])} down")

    with (OUTDIR / "L1000CDS2_hits_long.tsv").open(
        "w", encoding="utf-8", newline=""
    ) as handle:
        fieldnames = [
            "signature",
            "pert_desc",
            "pert_id",
            "pubchem_id",
            "cell_id",
            "score",
            "overlap_up_down",
            "overlap_down_up",
            "DEGcount",
            "pert_dose",
            "pert_dose_unit",
            "pert_time",
            "pert_time_unit",
            "sig_id",
        ]
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for hit in all_hits:
            overlap = hit.get("overlap", {}) or {}
            writer.writerow(
                {
                    "signature": hit["signature"],
                    "pert_desc": hit.get("pert_desc", ""),
                    "pert_id": hit.get("pert_id", ""),
                    "pubchem_id": hit.get("pubchem_id", ""),
                    "cell_id": hit.get("cell_id", ""),
                    "score": hit.get("score", ""),
                    "overlap_up_down": overlap.get("up/dn", ""),
                    "overlap_down_up": overlap.get("dn/up", ""),
                    "DEGcount": hit.get("DEGcount", ""),
                    "pert_dose": hit.get("pert_dose", ""),
                    "pert_dose_unit": hit.get("pert_dose_unit", ""),
                    "pert_time": hit.get("pert_time", ""),
                    "pert_time_unit": hit.get("pert_time_unit", ""),
                    "sig_id": hit.get("sig_id", ""),
                }
            )

    grouped: dict[str, list[dict]] = defaultdict(list)
    for hit in all_hits:
        key = (
            str(hit.get("pubchem_id", ""))
            or str(hit.get("pert_id", ""))
            or str(hit.get("pert_desc", "")).lower()
        )
        grouped[key].append(hit)
    summary = []
    for key, hits in grouped.items():
        names = [
            str(hit.get("pert_desc", ""))
            for hit in hits
            if hit.get("pert_desc") not in ("", "-666", None)
        ]
        compound = Counter(names).most_common(1)[0][0] if names else key
        summary.append(
            {
                "compound": compound,
                "compound_key": key,
                "max_score": max(float(hit.get("score", 0)) for hit in hits),
                "mean_score": sum(float(hit.get("score", 0)) for hit in hits)
                / len(hits),
                "signature_hits": len({hit["signature"] for hit in hits}),
                "cell_lines": len({hit.get("cell_id", "") for hit in hits}),
                "gut_cell_hits": sum(
                    hit.get("cell_id", "")
                    in {"HT29", "HCT116", "CACO2", "SW480", "COLO205"}
                    for hit in hits
                ),
                "pubchem_ids": " ".join(
                    sorted(
                        {
                            str(hit.get("pubchem_id", ""))
                            for hit in hits
                            if hit.get("pubchem_id")
                        }
                    )
                ),
                "pert_ids": " ".join(
                    sorted(
                        {
                            str(hit.get("pert_id", ""))
                            for hit in hits
                            if hit.get("pert_id")
                        }
                    )
                ),
                "signatures": " ".join(
                    sorted({hit["signature"] for hit in hits})
                ),
            }
        )
    summary.sort(
        key=lambda row: (
            row["max_score"],
            row["signature_hits"],
            row["gut_cell_hits"],
            row["cell_lines"],
        ),
        reverse=True,
    )
    with (OUTDIR / "L1000CDS2_compound_summary.tsv").open(
        "w", encoding="utf-8", newline=""
    ) as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=list(summary[0]),
            delimiter="\t",
        )
        writer.writeheader()
        writer.writerows(summary)
    (OUTDIR / "L1000CDS2_signature_manifest.json").write_text(
        json.dumps(signature_inventory, indent=2),
        encoding="utf-8",
    )
    print(f"Wrote {len(all_hits)} hits and {len(summary)} compounds")


if __name__ == "__main__":
    main()
