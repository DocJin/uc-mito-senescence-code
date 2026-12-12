#!/usr/bin/env python3
"""Run conservative single-instrument cis-MR with GTEx colon eQTLs."""

from __future__ import annotations

import csv
import math
from pathlib import Path
from statistics import NormalDist


EQTL_PATH = Path(
    "data/external_strengthening/gtex/"
    "GTEx_v10_candidate_colon_significant_eqtls.tsv"
)
GWAS_PATHS = {
    "MTHFD2": Path(
        "data/external_strengthening/gwas_catalog/finngen/"
        "FinnGen_R12_UC_MTHFD2_locus.tsv"
    ),
    "ME2": Path(
        "data/external_strengthening/gwas_catalog/finngen/"
        "FinnGen_R12_UC_ME2_locus.tsv"
    ),
}
OUTDIR = Path("outputs/strengthening")
COLON_N = {"Colon_Sigmoid": 418, "Colon_Transverse": 477}
NORMAL = NormalDist()


def read_tsv(path: Path) -> list[dict]:
    with path.open("r", encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def normalize_chromosome(value: str) -> str:
    return value.removeprefix("chr")


def match_variant(eqtl: dict, gwas_rows: list[dict]) -> tuple[dict, bool] | None:
    rs_id = eqtl["snpId"]
    for row in gwas_rows:
        rsids = {item.strip() for item in row["rsids"].split(",") if item.strip()}
        same_site = (
            normalize_chromosome(row["chromosome"])
            == normalize_chromosome(eqtl["chromosome"])
            and int(row["position"]) == int(eqtl["pos"])
        )
        if rs_id in rsids or same_site:
            ref = row["ref"].upper()
            alt = row["alt"].upper()
            parts = eqtl["variantId"].split("_")
            eqtl_ref, eqtl_alt = parts[-3].upper(), parts[-2].upper()
            if (ref, alt) == (eqtl_ref, eqtl_alt):
                return row, False
            if (ref, alt) == (eqtl_alt, eqtl_ref):
                return row, True
    return None


def main() -> None:
    OUTDIR.mkdir(parents=True, exist_ok=True)
    eqtl_rows = read_tsv(EQTL_PATH)
    gwas_rows = {gene: read_tsv(path) for gene, path in GWAS_PATHS.items()}
    results = []
    for gene in ("MTHFD2", "ME2"):
        gene_eqtls = [row for row in eqtl_rows if row["geneSymbol"] == gene]
        for tissue in ("Colon_Sigmoid", "Colon_Transverse"):
            tissue_rows = [
                row for row in gene_eqtls if row["tissueSiteDetailId"] == tissue
            ]
            if not tissue_rows:
                results.append(
                    {
                        "gene": gene,
                        "tissue": tissue,
                        "status": "no significant cis-eQTL",
                    }
                )
                continue
            instrument = None
            match = None
            for candidate in sorted(
                tissue_rows, key=lambda row: float(row["pValue"])
            ):
                candidate_match = match_variant(
                    candidate, gwas_rows[gene]
                )
                if candidate_match is not None:
                    instrument = candidate
                    match = candidate_match
                    break
            if instrument is None or match is None:
                results.append(
                    {
                        "gene": gene,
                        "tissue": tissue,
                        "instrument_rsid": "",
                        "status": "instrument absent or alleles incompatible",
                    }
                )
                continue
            outcome, flip = match
            exposure_beta = float(instrument["nes"])
            exposure_p = float(instrument["pValue"])
            exposure_t = abs(NORMAL.inv_cdf(exposure_p / 2))
            exposure_se = abs(exposure_beta) / exposure_t
            outcome_beta = float(outcome["beta"]) * (-1 if flip else 1)
            outcome_se = float(outcome["se"])
            ratio = outcome_beta / exposure_beta
            ratio_se = math.sqrt(
                (outcome_se / exposure_beta) ** 2
                + (
                    outcome_beta
                    * exposure_se
                    / (exposure_beta**2)
                )
                ** 2
            )
            z_value = ratio / ratio_se
            p_value = 2 * (1 - NORMAL.cdf(abs(z_value)))
            results.append(
                {
                    "gene": gene,
                    "tissue": tissue,
                    "instrument_rsid": instrument["snpId"],
                    "instrument_variant": instrument["variantId"],
                    "exposure_beta_nes": exposure_beta,
                    "exposure_se": exposure_se,
                    "exposure_p": exposure_p,
                    "outcome_beta": outcome_beta,
                    "outcome_se": outcome_se,
                    "outcome_p": outcome["p_value"],
                    "alleles_flipped": int(flip),
                    "wald_ratio_log_or_per_sd": ratio,
                    "wald_ratio_se": ratio_se,
                    "wald_z": z_value,
                    "wald_p": p_value,
                    "status": "ok",
                }
            )

    fieldnames = sorted({key for row in results for key in row})
    with (OUTDIR / "cis_MR_GTEx_colon_FinnGen_UC.tsv").open(
        "w", encoding="utf-8", newline=""
    ) as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(results)
    for row in results:
        if row.get("status") == "ok":
            print(
                f"{row['gene']} {row['tissue']}: "
                f"OR={math.exp(row['wald_ratio_log_or_per_sd']):.3f}, "
                f"P={row['wald_p']:.4g}"
            )
        else:
            print(
                f"{row['gene']} {row['tissue']}: {row.get('status')}"
            )


if __name__ == "__main__":
    main()
