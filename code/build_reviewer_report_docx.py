#!/usr/bin/env python3
"""Create a Word version of the first-reviewer report."""

from __future__ import annotations

import re
from pathlib import Path

from docx import Document
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.shared import Cm, Pt, RGBColor

from build_manuscript_docx import (
    add_inline,
    add_page_number,
    configure_page,
    configure_styles,
)


ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / "outputs" / "31_first_reviewer_report.md"
OUTPUT = ROOT / "outputs" / "manuscript" / "UC_mitochondrial_senescence_first_reviewer_report.docx"


def main() -> None:
    document = Document()
    configure_page(document)
    configure_styles(document)
    document.sections[0].header.paragraphs[0].text = "First reviewer report"
    document.core_properties.title = "First Reviewer Report"

    lines = SOURCE.read_text(encoding="utf-8").splitlines()
    for index, raw_line in enumerate(lines):
        line = raw_line.strip()
        if not line:
            continue
        if line.startswith("# "):
            title = document.add_paragraph(style="Title")
            title.alignment = WD_ALIGN_PARAGRAPH.CENTER
            run = title.add_run(line[2:])
            run.font.name = "Arial"
            run.font.size = Pt(17)
            run.bold = True
        elif line.startswith("## "):
            document.add_heading(line[3:], level=1)
        elif line.startswith("### "):
            document.add_heading(line[4:], level=2)
        elif line.startswith("- "):
            paragraph = document.add_paragraph(style="List Bullet")
            add_inline(paragraph, line[2:])
        elif re.match(r"^\d+\.\s", line):
            paragraph = document.add_paragraph(style="List Number")
            add_inline(paragraph, re.sub(r"^\d+\.\s+", "", line))
        else:
            paragraph = document.add_paragraph()
            add_inline(paragraph, line)

    document.save(OUTPUT)
    print(f"Wrote: {OUTPUT}")


if __name__ == "__main__":
    main()
