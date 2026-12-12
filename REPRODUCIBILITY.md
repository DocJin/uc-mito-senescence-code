# Reproducibility

## Runtime

- R 4.6.2
- Python 3.15
- Python: NumPy, python-docx
- R: limma, metafor, GEOquery, glmnet, ranger, e1071, pROC, ggplot2, readxl, writexl, rtracklayer, nlme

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
9. figure, workbook, and manuscript generation.

Raw and processed result data are intentionally excluded from this public code-only repository.
