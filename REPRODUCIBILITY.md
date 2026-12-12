# Reproducibility

## Runtime

- R 4.6.2
- Python 3.15
- Python: NumPy, SciPy, DuckDB 2.0.1, RDKit 2026.9.3, Meeko 0.8.0, python-docx
- R: limma, metafor, GEOquery, glmnet, ranger, e1071, pROC, ggplot2, readxl, writexl, rtracklayer, nlme, scTenifoldKnk 2.0.0
- AutoDock Vina 1.2.7

## Required public inputs

Expression and metadata:

- GSE75214
- GSE87466
- GSE38713
- GSE179285
- GSE16879
- GSE193677
- GSE125527
- GSE116222

Annotations:

- MitoCarta3.0
- HAGR CellAge and GenAge
- Gene Ontology and GOA human
- KEGG human pathway links
- STRING v12.0
- NCBI Gene
- eQTLGen significant cis-eQTL file
- GTEx v10 colon eQTL and SuSiE credible sets (eQTL Catalogue release 8)
- FinnGen release 12 endpoint K11_UC_STRICT2
- ChEMBL target-specific activities
- LINCS L1000CDS2 (`cpcd-gse70138-v1.0`)
- RCSB PDB, AlphaFold DB, and PubChem

## Execution

Run scripts from the project root. Public accession identifiers and expected file names are encoded in the download, sample-selection, and analysis scripts. The exact execution order is:

1. sample selection and data auditing;
2. matrix preprocessing;
3. discovery meta-analysis and candidate construction;
4. stability and internal validation;
5. external validation and calibration;
6. tissue-state and treatment-response analysis;
7. single-cell composition and pseudobulk analysis;
8. functional and eQTL annotation;
9. GTEx/FinnGen cis-MR and credible-set overlap;
10. scTenifoldKnk virtual knockout with negative controls;
11. L1000CDS2 reversal with random-signature controls;
12. ligand preparation and AutoDock Vina docking;
13. figure, workbook, and manuscript generation.

Raw and processed result data are intentionally excluded from this public code-only repository.

The `software_stubs/gemmi.py` shim is included only so Meeko ligand preparation
can run on Python 3.15 when a native gemmi wheel is unavailable. It is not used
for CIF-template functionality.
