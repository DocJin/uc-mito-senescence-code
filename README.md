# UC mitochondrial senescence analysis code

Public code-only companion repository for a multi-cohort transcriptomic and single-cell study of mitochondrial senescence-related candidate genes in ulcerative colitis.

This repository intentionally contains **only analysis code and reproducibility instructions**.

It does **not** contain:

- manuscript text or Word documents;
- figures;
- processed result tables;
- raw or processed participant-level data;
- large GEO archives.

The manuscript, figures, and results are retained privately during preparation.

## Scope

The scripts cover:

- GEO sample selection and data auditing;
- expression preprocessing;
- cohort-specific limma and meta-analysis;
- MitoCarta3.0-HAGR candidate construction;
- stability selection and model validation;
- tissue-state and treatment-response analysis;
- single-cell pseudobulk and composition analysis;
- eQTL, GO, KEGG, and STRING annotation;
- targeted GTEx v10 and FinnGen cis-MR extraction;
- eQTL Catalogue credible-set overlap;
- scTenifoldKnk virtual knockout with negative controls;
- L1000CDS2 transcriptomic reversal with random-signature controls;
- ChEMBL ligand extraction, RDKit/Meeko preparation, and AutoDock Vina docking;
- figure and manuscript-generation utilities.

## Reproduction

Inputs must be obtained from the public accessions and annotation resources described in the study methods. Place them in the directory structure expected by the scripts. No result or participant-level data are committed here.

The targeted strengthening scripts use public resources from GTEx v10, eQTL
Catalogue release 8, FinnGen release 12, ChEMBL, L1000CDS2, RCSB PDB,
AlphaFold DB, and PubChem. Multi-gigabyte archives are queried or subset rather
than committed.
