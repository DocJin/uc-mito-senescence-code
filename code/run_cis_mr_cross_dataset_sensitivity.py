#!/usr/bin/env python3
"""Cross-dataset sentinel cis-MR sensitivity for ME2."""

from __future__ import annotations

import csv
import math
from pathlib import Path
from statistics import NormalDist


EQTL = Path(
    "data/external_strengthening/gtex/"
    "GTEx_v10_candidate_colon_significant_eqtls.tsv"
)
GWAS = Path(
    "data/external_strengthening/gwas_catalog/finngen/"
    "FinnGen_R12_UC_ME2_locus.tsv"
)
OUT = Path("outputs/strengthening/cis_MR_cross_dataset_sensitivity.tsv")
RSID = "rs2427777"
TISSUE = "Colon_Sigmoid"
NORMAL = NormalDist()


def read_tsv(path: Path) -> list[dict]:
    with path.open("r", encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def main() -> None:
    eqtl = next(
        row
        for row in read_tsv(EQTL)
        if row["geneSymbol"] == "ME2"
        and row["snpId"] == RSID
        and row["tissueSiteDetailId"] == TISSUE
    )
    gwas = next(
        row
        for row in read_tsv(GWAS)
        if RSID in row["rsids"].split(",")
    )
    exposure_beta = float(eqtl["nes"])
    exposure_p = float(eqtl["pValue"])
    exposure_se = abs(exposure_beta) / abs(
        NORMAL.inv_cdf(exposure_p / 2)
    )
    outcome_beta = float(gwas["beta"])
    outcome_se = float(gwas["se"])
    ratio = outcome_beta / exposure_beta
    ratio_se = math.sqrt(
        (outcome_se / exposure_beta) ** 2
        + (outcome_beta * exposure_se / exposure_beta**2) ** 2
    )
    z_value = ratio / ratio_se
    p_value = 2 * (1 - NORMAL.cdf(abs(z_value)))
    row = {
        "gene": "ME2",
        "tissue": TISSUE,
        "instrument_rsid": RSID,
        "selection": "GTEx and eQTLGen top-hit overlap",
        "exposure_beta_nes": exposure_beta,
        "exposure_se": exposure_se,
        "exposure_p": exposure_p,
        "outcome_beta": outcome_beta,
        "outcome_se": outcome_se,
        "outcome_p": gwas["p_value"],
        "wald_ratio_log_or_per_sd": ratio,
        "wald_ratio_se": ratio_se,
        "wald_z": z_value,
        "wald_p": p_value,
    }
    with OUT.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(row), delimiter="\t")
        writer.writeheader()
        writer.writerow(row)
    print(row)


if __name__ == "__main__":
    main()
