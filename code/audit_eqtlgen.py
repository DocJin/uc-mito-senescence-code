#!/usr/bin/env python3
"""Audit candidate genes in an eQTLGen significant-pair summary file."""

from __future__ import annotations

import argparse
import csv
import gzip
import math
from collections import Counter, defaultdict
from pathlib import Path


TARGET_GENES = ("MTHFD2", "ME2", "PYCR1", "CAT", "SOD2", "GPX4")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", required=True, type=Path)
    parser.add_argument("--outdir", required=True, type=Path)
    parser.add_argument("--top-n", type=int, default=20)
    parser.add_argument(
        "--genes",
        nargs="*",
        default=list(TARGET_GENES),
        help="Gene symbols to audit",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)
    targets = set(args.genes)

    rows_by_gene: dict[str, list[dict[str, object]]] = defaultdict(list)
    pair_counts: Counter[str] = Counter()
    min_p = {gene: math.inf for gene in targets}
    min_fdr = {gene: math.inf for gene in targets}
    max_abs_z = {gene: 0.0 for gene in targets}
    max_samples = {gene: 0 for gene in targets}
    total_rows = 0

    with gzip.open(args.input, "rt", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {
            "Pvalue",
            "SNP",
            "SNPChr",
            "SNPPos",
            "AssessedAllele",
            "OtherAllele",
            "Zscore",
            "Gene",
            "GeneSymbol",
            "GeneChr",
            "GenePos",
            "NrCohorts",
            "NrSamples",
            "FDR",
            "BonferroniP",
        }
        missing = required.difference(reader.fieldnames or [])
        if missing:
            raise ValueError(f"Missing required columns: {sorted(missing)}")

        for row in reader:
            total_rows += 1
            gene = row["GeneSymbol"]
            if gene not in targets:
                continue

            p_value = float(row["Pvalue"])
            z_score = float(row["Zscore"])
            fdr = float(row["FDR"])
            samples = int(row["NrSamples"])

            pair_counts[gene] += 1
            min_p[gene] = min(min_p[gene], p_value)
            min_fdr[gene] = min(min_fdr[gene], fdr)
            max_abs_z[gene] = max(max_abs_z[gene], abs(z_score))
            max_samples[gene] = max(max_samples[gene], samples)

            row["Zscore_float"] = z_score
            rows_by_gene[gene].append(row)

    summary_path = args.outdir / "eQTLGen_candidate_summary.tsv"
    with summary_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(
            [
                "GeneSymbol",
                "SignificantPairs",
                "MinP",
                "MaxAbsZ",
                "MaxSamples",
                "MinFDR",
            ]
        )
        for gene in sorted(targets):
            count = pair_counts[gene]
            writer.writerow(
                [
                    gene,
                    count,
                    "" if count == 0 else min_p[gene],
                    "" if count == 0 else max_abs_z[gene],
                    "" if count == 0 else max_samples[gene],
                    "" if count == 0 else min_fdr[gene],
                ]
            )

    top_path = args.outdir / "eQTLGen_candidate_top_hits.tsv"
    with top_path.open("w", encoding="utf-8", newline="") as handle:
        fieldnames = [
            "Pvalue",
            "SNP",
            "SNPChr",
            "SNPPos",
            "AssessedAllele",
            "OtherAllele",
            "Zscore",
            "Gene",
            "GeneSymbol",
            "GeneChr",
            "GenePos",
            "NrCohorts",
            "NrSamples",
            "FDR",
            "BonferroniP",
        ]
        writer = csv.DictWriter(
            handle,
            fieldnames=fieldnames,
            delimiter="\t",
            extrasaction="ignore",
        )
        writer.writeheader()
        for gene in sorted(targets):
            ranked = sorted(
                rows_by_gene[gene],
                key=lambda row: abs(float(row["Zscore_float"])),
                reverse=True,
            )
            writer.writerows(ranked[: args.top_n])

    print(f"Total significant rows: {total_rows:,}")
    for gene in sorted(targets):
        print(f"{gene}\t{pair_counts[gene]:,}")
    print(f"Wrote: {summary_path}")
    print(f"Wrote: {top_path}")


if __name__ == "__main__":
    main()

