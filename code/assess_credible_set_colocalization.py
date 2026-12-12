#!/usr/bin/env python3
"""Screen eQTL credible sets against the FinnGen UC locus without full PP4."""

from __future__ import annotations

import csv
import math
from pathlib import Path

import duckdb


BASE = Path("data/external_strengthening")
OUTDIR = Path("outputs/strengthening/colocalization")
GWAS = {
    "MTHFD2": BASE / "gwas_catalog/finngen/FinnGen_R12_UC_MTHFD2_locus.tsv",
    "ME2": BASE / "gwas_catalog/finngen/FinnGen_R12_UC_ME2_locus.tsv",
}
CREDIBLE = {
    "Colon_Sigmoid": BASE / "predixcan/QTD000226.credible_sets.parquet",
    "Colon_Transverse": BASE / "predixcan/QTD000231.credible_sets.parquet",
}
GENE_ENSEMBL = {
    "MTHFD2": "ENSG00000065911",
    "ME2": "ENSG00000082212",
}


def read_tsv(path: Path) -> list[dict]:
    with path.open("r", encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def binomial_tail_at_least(n: int, k: int, p: float) -> float:
    return min(
        1.0,
        sum(
            math.comb(n, i) * p**i * (1 - p) ** (n - i)
            for i in range(k, n + 1)
        ),
    )


def main() -> None:
    OUTDIR.mkdir(parents=True, exist_ok=True)
    con = duckdb.connect()
    summary = []
    matched_rows = []
    for gene, ensembl_id in GENE_ENSEMBL.items():
        gwas_rows = read_tsv(GWAS[gene])
        gwas_by_allele = {
            (
                row["chromosome"],
                int(row["position"]),
                row["ref"].upper(),
                row["alt"].upper(),
            ): row
            for row in gwas_rows
        }
        for tissue, parquet in CREDIBLE.items():
            cursor = con.execute(
                """
                SELECT *
                FROM read_parquet(?)
                WHERE gene_id = ?
                ORDER BY pip DESC
                """,
                [str(parquet), ensembl_id],
            )
            columns = [item[0] for item in cursor.description]
            rows = [dict(zip(columns, row)) for row in cursor.fetchall()]
            if not rows:
                summary.append(
                    {
                        "gene": gene,
                        "tissue": tissue,
                        "credible_set_available": 0,
                        "status": "no credible set for candidate gene",
                    }
                )
                continue
            unique_variants = {
                (
                    str(row["chromosome"]),
                    int(row["position"]),
                    str(row["ref"]).upper(),
                    str(row["alt"]).upper(),
                ): row
                for row in rows
            }
            matches = []
            for key, eqtl_row in unique_variants.items():
                gwas_row = gwas_by_allele.get(key)
                if gwas_row is None:
                    continue
                matches.append((eqtl_row, gwas_row))
                matched_rows.append(
                    {
                        "gene": gene,
                        "tissue": tissue,
                        "variant": eqtl_row["variant"],
                        "rsid": eqtl_row["rsid"],
                        "eqtl_beta": eqtl_row["beta"],
                        "eqtl_se": eqtl_row["se"],
                        "eqtl_p": eqtl_row["pvalue"],
                        "eqtl_pip": eqtl_row["pip"],
                        "gwas_beta": gwas_row["beta"],
                        "gwas_se": gwas_row["se"],
                        "gwas_p": gwas_row["p_value"],
                    }
                )
            if not matches:
                summary.append(
                    {
                        "gene": gene,
                        "tissue": tissue,
                        "credible_set_available": 1,
                        "credible_set_variants": len(unique_variants),
                        "matched_gwas_variants": 0,
                        "status": "no allele-compatible FinnGen variants",
                    }
                )
                continue
            gwas_p_values = [float(row[1]["p_value"]) for row in matches]
            nominal = sum(value < 0.05 for value in gwas_p_values)
            nominal_p = binomial_tail_at_least(len(matches), nominal, 0.05)
            lead_eqtl, lead_gwas = max(
                matches, key=lambda pair: float(pair[0]["pip"])
            )
            summary.append(
                {
                    "gene": gene,
                    "tissue": tissue,
                    "credible_set_available": 1,
                    "credible_set_variants": len(unique_variants),
                    "matched_gwas_variants": len(matches),
                    "fraction_gwas_p_lt_0_05": nominal / len(matches),
                    "binomial_p_for_nominal_enrichment": nominal_p,
                    "best_gwas_p_in_credible_set": min(gwas_p_values),
                    "lead_pip_variant": lead_eqtl["variant"],
                    "lead_pip_rsid": lead_eqtl["rsid"],
                    "lead_pip": lead_eqtl["pip"],
                    "lead_pip_gwas_p": lead_gwas["p_value"],
                    "status": "descriptive credible-set overlap only",
                }
            )

    fieldnames = sorted({key for row in summary for key in row})
    with (OUTDIR / "credible_set_overlap_summary.tsv").open(
        "w", encoding="utf-8", newline=""
    ) as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(summary)
    with (OUTDIR / "credible_set_variant_overlap.tsv").open(
        "w", encoding="utf-8", newline=""
    ) as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=list(matched_rows[0]),
            delimiter="\t",
        )
        writer.writeheader()
        writer.writerows(matched_rows)
    for row in summary:
        print(row)


if __name__ == "__main__":
    main()
