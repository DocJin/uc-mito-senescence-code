#!/usr/bin/env python3
"""Insert the final GitHub repository URL into the generated Word manuscript."""

from __future__ import annotations

from pathlib import Path

from docx import Document
from docx.oxml.ns import qn


OLD_REPOSITORY_URL = "https://github.com/DocJin/uc-mito-senescence-paper1"
REPOSITORY_URL = "https://github.com/DocJin/uc-mito-senescence-code"
PLACEHOLDER = "GITHUB_REPOSITORY_URL_PLACEHOLDER"
DOCX = Path("outputs/manuscript/UC_mitochondrial_senescence_manuscript.docx")


def main() -> None:
    document = Document(DOCX)
    replacements = 0
    for text_element in document.element.body.iter(qn("w:t")):
        if text_element.text and (
            PLACEHOLDER in text_element.text
            or OLD_REPOSITORY_URL in text_element.text
            or "Code and materials:" in text_element.text
            or "Analysis code, final figures" in text_element.text
            or "Raw GEO data and multi-gigabyte" in text_element.text
        ):
            text_element.text = text_element.text.replace(
                PLACEHOLDER,
                REPOSITORY_URL,
            ).replace(
                OLD_REPOSITORY_URL,
                REPOSITORY_URL,
            ).replace(
                "Code and materials:",
                "Analysis code:",
            ).replace(
                "Analysis code, final figures, result tables, and manuscript sources are provided at",
                "Analysis code is publicly available at",
            ).replace(
                "Raw GEO data and multi-gigabyte archival files are not committed to the repository; acquisition manifests and checksums are provided.",
                "Manuscript text, result tables, and figures are retained privately during preparation. Raw GEO data and multi-gigabyte archival files are not committed to the code repository.",
            )
            replacements += 1
    for relationship in document.part.rels.values():
        if (
            PLACEHOLDER in relationship.target_ref
            or OLD_REPOSITORY_URL in relationship.target_ref
        ):
            relationship._target = relationship.target_ref.replace(  # noqa: SLF001
                PLACEHOLDER,
                REPOSITORY_URL,
            ).replace(OLD_REPOSITORY_URL, REPOSITORY_URL)
            replacements += 1
    document.save(DOCX)
    print(f"Updated {replacements} repository-link references in {DOCX}")


if __name__ == "__main__":
    main()
