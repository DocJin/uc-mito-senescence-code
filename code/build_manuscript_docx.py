#!/usr/bin/env python3
"""Build a journal-style Word manuscript from the final Markdown draft."""

from __future__ import annotations

import re
from pathlib import Path

from docx import Document
from docx.enum.section import WD_SECTION
from docx.enum.style import WD_STYLE_TYPE
from docx.enum.table import WD_CELL_VERTICAL_ALIGNMENT, WD_TABLE_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH, WD_BREAK, WD_LINE_SPACING
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Cm, Inches, Pt, RGBColor


ROOT = Path(__file__).resolve().parents[2]
MARKDOWN = ROOT / "outputs" / "13_manuscript_full_draft_v3.md"
OUTPUT = ROOT / "outputs" / "manuscript" / "UC_mitochondrial_senescence_manuscript.docx"
REPOSITORY_URL = "https://github.com/DocJin/uc-mito-senescence-code"

FIGURE_FILES = {
    1: "Figure1_study_design.png",
    2: "Figure2_cohort_PCA.png",
    3: "Figure3_meta_analysis.png",
    4: "Figure4_stability_selection.png",
    5: "Figure5_functional_enrichment.png",
    6: "Figure6_model_performance.png",
    7: "Figure7_tissue_state_activity.png",
    8: "Figure8_single_cell.png",
    9: "Figure9_infliximab_treatment_response.png",
    10: "Figure10_model_component_comparison.png",
    11: "Figure11_candidate_evidence_integration.png",
    12: "Figure12_clinical_context.png",
    13: "Figure13_gene_pair_coherence.png",
    14: "Figure14_GSE193677_sampling_sensitivity.png",
    15: "Figure15_GSE193677_region_sensitivity.png",
    16: "Figure16_meta_influence.png",
    17: "Figure17_GSE193677_mixed_models.png",
}
STRENGTHENING_FIGURE_FILES = {
    18: "Figure18_virtual_knockout.png",
    19: "Figure19_L1000CDS2_drug_reversal.png",
    20: "Figure20_targeted_molecular_docking.png",
}


def set_cell_shading(cell, fill: str) -> None:
    tc_pr = cell._tc.get_or_add_tcPr()
    shading = OxmlElement("w:shd")
    shading.set(qn("w:fill"), fill)
    tc_pr.append(shading)


def add_page_number(paragraph) -> None:
    run = paragraph.add_run()
    begin = OxmlElement("w:fldChar")
    begin.set(qn("w:fldCharType"), "begin")
    instruction = OxmlElement("w:instrText")
    instruction.set(qn("xml:space"), "preserve")
    instruction.text = " PAGE "
    separate = OxmlElement("w:fldChar")
    separate.set(qn("w:fldCharType"), "separate")
    text = OxmlElement("w:t")
    text.text = "1"
    end = OxmlElement("w:fldChar")
    end.set(qn("w:fldCharType"), "end")
    run._r.extend([begin, instruction, separate, text, end])


def add_toc(paragraph) -> None:
    run = paragraph.add_run()
    begin = OxmlElement("w:fldChar")
    begin.set(qn("w:fldCharType"), "begin")
    instruction = OxmlElement("w:instrText")
    instruction.set(qn("xml:space"), "preserve")
    instruction.text = ' TOC \\o "1-3" \\h \\z \\u '
    separate = OxmlElement("w:fldChar")
    separate.set(qn("w:fldCharType"), "separate")
    placeholder = OxmlElement("w:t")
    placeholder.text = "Right-click and update field to refresh the table of contents."
    end = OxmlElement("w:fldChar")
    end.set(qn("w:fldCharType"), "end")
    run._r.extend([begin, instruction, separate, placeholder, end])


def set_repeat_table_header(row) -> None:
    tr_pr = row._tr.get_or_add_trPr()
    table_header = OxmlElement("w:tblHeader")
    table_header.set(qn("w:val"), "true")
    tr_pr.append(table_header)


def add_hyperlink(paragraph, text: str, url: str) -> None:
    part = paragraph.part
    relationship_id = part.relate_to(
        url,
        "http://schemas.openxmlformats.org/officeDocument/2006/relationships/hyperlink",
        is_external=True,
    )
    hyperlink = OxmlElement("w:hyperlink")
    hyperlink.set(qn("r:id"), relationship_id)
    run = OxmlElement("w:r")
    run_properties = OxmlElement("w:rPr")
    color = OxmlElement("w:color")
    color.set(qn("w:val"), "0563C1")
    underline = OxmlElement("w:u")
    underline.set(qn("w:val"), "single")
    run_properties.extend([color, underline])
    text_element = OxmlElement("w:t")
    text_element.text = text
    run.extend([run_properties, text_element])
    hyperlink.append(run)
    paragraph._p.append(hyperlink)


def add_inline(paragraph, text: str) -> None:
    text = text.replace("`", "")
    pattern = re.compile(r"(\*\*.+?\*\*|\*[^*]+?\*)")
    cursor = 0
    for match in pattern.finditer(text):
        if match.start() > cursor:
            paragraph.add_run(text[cursor : match.start()])
        token = match.group(0)
        if token.startswith("**"):
            run = paragraph.add_run(token[2:-2])
            run.bold = True
        else:
            run = paragraph.add_run(token[1:-1])
            run.italic = True
        cursor = match.end()
    if cursor < len(text):
        paragraph.add_run(text[cursor:])


def configure_styles(document: Document) -> None:
    styles = document.styles
    normal = styles["Normal"]
    normal.font.name = "Times New Roman"
    normal.font.size = Pt(11)
    normal.paragraph_format.space_after = Pt(6)
    normal.paragraph_format.line_spacing = 1.15
    normal.paragraph_format.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY

    for style_name, size, before, after in (
        ("Title", 18, 0, 12),
        ("Heading 1", 16, 14, 8),
        ("Heading 2", 13, 12, 6),
        ("Heading 3", 11, 10, 4),
    ):
        style = styles[style_name]
        style.font.name = "Arial"
        style.font.size = Pt(size)
        style.font.bold = True
        style.font.color.rgb = RGBColor(28, 47, 58)
        style.paragraph_format.space_before = Pt(before)
        style.paragraph_format.space_after = Pt(after)
        style.paragraph_format.keep_with_next = True

    if "Manuscript Caption" not in styles:
        caption = styles.add_style("Manuscript Caption", WD_STYLE_TYPE.PARAGRAPH)
    else:
        caption = styles["Manuscript Caption"]
    caption.font.name = "Arial"
    caption.font.size = Pt(9)
    caption.font.color.rgb = RGBColor(70, 70, 70)
    caption.paragraph_format.space_before = Pt(4)
    caption.paragraph_format.space_after = Pt(10)
    caption.paragraph_format.line_spacing = 1.0
    caption.paragraph_format.alignment = WD_ALIGN_PARAGRAPH.CENTER

    if "Table Text" not in styles:
        table_text = styles.add_style("Table Text", WD_STYLE_TYPE.PARAGRAPH)
    else:
        table_text = styles["Table Text"]
    table_text.font.name = "Arial"
    table_text.font.size = Pt(8)
    table_text.paragraph_format.space_before = Pt(0)
    table_text.paragraph_format.space_after = Pt(0)
    table_text.paragraph_format.line_spacing = 1.0


def configure_page(document: Document) -> None:
    section = document.sections[0]
    section.page_width = Cm(21.0)
    section.page_height = Cm(29.7)
    section.top_margin = Cm(2.4)
    section.bottom_margin = Cm(2.2)
    section.left_margin = Cm(2.35)
    section.right_margin = Cm(2.35)
    section.header_distance = Cm(1.0)
    section.footer_distance = Cm(1.0)

    header = section.header.paragraphs[0]
    header.alignment = WD_ALIGN_PARAGRAPH.CENTER
    run = header.add_run(
        "UC mitochondrial senescence-related candidate genes | manuscript"
    )
    run.font.name = "Arial"
    run.font.size = Pt(8)
    run.font.color.rgb = RGBColor(100, 100, 100)

    footer = section.footer.paragraphs[0]
    footer.alignment = WD_ALIGN_PARAGRAPH.CENTER
    footer.add_run("Page ")
    add_page_number(footer)

    document.core_properties.title = (
        "Multi-cohort Transcriptomic and Single-cell Characterization of "
        "Mitochondrial Senescence-Related Candidate Genes and Immune-Cell "
        "Context in Ulcerative Colitis"
    )
    document.core_properties.subject = (
        "Complete-data multi-cohort transcriptomic and single-cell analysis"
    )
    document.core_properties.keywords = (
        "ulcerative colitis; MTHFD2; ME2; senescence; mitochondria; single-cell"
    )
    document.core_properties.comments = (
        "Generated from outputs/13_manuscript_full_draft_v3.md"
    )

    settings = document.settings._element
    update_fields = OxmlElement("w:updateFields")
    update_fields.set(qn("w:val"), "true")
    settings.append(update_fields)


def add_title_page(document: Document, title: str) -> None:
    for _ in range(5):
        document.add_paragraph()
    title_paragraph = document.add_paragraph(style="Title")
    title_paragraph.alignment = WD_ALIGN_PARAGRAPH.CENTER
    title_paragraph.paragraph_format.line_spacing = 1.05
    title_run = title_paragraph.add_run(title)
    title_run.font.name = "Arial"
    title_run.font.size = Pt(18)
    title_run.bold = True

    subtitle = document.add_paragraph()
    subtitle.alignment = WD_ALIGN_PARAGRAPH.CENTER
    subtitle.paragraph_format.space_before = Pt(20)
    run = subtitle.add_run(
        "Complete-data multi-cohort transcriptomic and single-cell analysis"
    )
    run.font.name = "Arial"
    run.font.size = Pt(12)
    run.font.color.rgb = RGBColor(84, 101, 111)

    details = [
        "Manuscript draft",
        "Date: 12 December 2026",
        "Analyses completed; no pending manuscript markers",
        f"Analysis code: {REPOSITORY_URL}",
    ]
    for index, item in enumerate(details):
        paragraph = document.add_paragraph()
        paragraph.alignment = WD_ALIGN_PARAGRAPH.CENTER
        paragraph.paragraph_format.space_before = (
            Pt(130) if index == 0 else Pt(4)
        )
        run = paragraph.add_run(item)
        run.font.name = "Arial"
        run.font.size = Pt(9.5)
        run.font.color.rgb = RGBColor(90, 90, 90)

    document.add_page_break()
    document.add_heading("Contents", level=1)
    toc_paragraph = document.add_paragraph()
    add_toc(toc_paragraph)
    document.add_page_break()


def add_table(document: Document, rows: list[list[str]]) -> None:
    cleaned = [
        [cell.strip().replace("`", "") for cell in row]
        for row in rows
        if not all(re.fullmatch(r":?-{3,}:?", cell.strip()) for cell in row)
    ]
    if not cleaned:
        return
    width = max(len(row) for row in cleaned)
    table = document.add_table(rows=len(cleaned), cols=width)
    table.style = "Table Grid"
    table.alignment = WD_TABLE_ALIGNMENT.CENTER
    table.autofit = True
    for row_index, values in enumerate(cleaned):
        for column_index in range(width):
            cell = table.cell(row_index, column_index)
            cell.vertical_alignment = WD_CELL_VERTICAL_ALIGNMENT.CENTER
            text = values[column_index] if column_index < len(values) else ""
            paragraph = cell.paragraphs[0]
            paragraph.style = "Table Text"
            paragraph.alignment = (
                WD_ALIGN_PARAGRAPH.CENTER
                if row_index == 0 or column_index > 0
                else WD_ALIGN_PARAGRAPH.LEFT
            )
            add_inline(paragraph, text)
            if row_index == 0:
                for run in paragraph.runs:
                    run.bold = True
                set_cell_shading(cell, "DCE6EC")
        if row_index == 0:
            set_repeat_table_header(table.rows[0])
    document.add_paragraph()


def parse_body(document: Document, markdown_text: str, title: str) -> None:
    lines = markdown_text.splitlines()
    body_start = next(
        index for index, line in enumerate(lines) if line.strip() == "## Abstract"
    )
    lines = lines[body_start:]
    index = 0
    first_section = True
    page_break_sections = {
        "## Introduction",
        "## Methods",
        "## Results",
        "## Discussion",
        "## Conclusion",
        "## Figure legends",
        "## Key references",
    }
    while index < len(lines):
        line = lines[index].rstrip()
        stripped = line.strip()
        if not stripped or re.fullmatch(r"-{3,}", stripped):
            index += 1
            continue
        if stripped in page_break_sections:
            document.add_page_break()
        if stripped.startswith("#"):
            level = len(stripped) - len(stripped.lstrip("#"))
            text = stripped[level:].strip()
            if level == 2:
                heading = document.add_heading(text, level=1)
                heading.alignment = WD_ALIGN_PARAGRAPH.LEFT
            elif level == 3:
                heading = document.add_heading(text, level=2)
                heading.alignment = WD_ALIGN_PARAGRAPH.LEFT
            else:
                heading = document.add_heading(text, level=3)
                heading.alignment = WD_ALIGN_PARAGRAPH.LEFT
            first_section = False
            index += 1
            continue
        if stripped.startswith("|") and index + 1 < len(lines):
            table_rows = []
            while index < len(lines) and lines[index].strip().startswith("|"):
                row = [
                    value.strip()
                    for value in lines[index].strip().strip("|").split("|")
                ]
                table_rows.append(row)
                index += 1
            add_table(document, table_rows)
            continue
        if stripped.startswith("- "):
            paragraph = document.add_paragraph(style="List Bullet")
            add_inline(paragraph, stripped[2:])
            index += 1
            continue
        numbered = re.match(r"^(\d+)\.\s+(.*)$", stripped)
        if numbered:
            paragraph = document.add_paragraph(style="List Number")
            add_inline(paragraph, numbered.group(2))
            index += 1
            continue
        if stripped.startswith(">"):
            paragraph = document.add_paragraph()
            paragraph.paragraph_format.left_indent = Cm(0.7)
            paragraph.paragraph_format.right_indent = Cm(0.7)
            run = paragraph.add_run(stripped.lstrip("> "))
            run.italic = True
            run.font.color.rgb = RGBColor(75, 75, 75)
            index += 1
            continue

        paragraph = document.add_paragraph()
        add_inline(paragraph, stripped)
        index += 1


def extract_legends(markdown_text: str) -> dict[int, str]:
    legends = {}
    for line in markdown_text.splitlines():
        match = re.match(r"\*\*Figure\s+(\d+)\.\*\*\s*(.*)", line.strip())
        if match:
            legends[int(match.group(1))] = match.group(2)
    return legends


def add_figures(document: Document, legends: dict[int, str]) -> None:
    document.add_page_break()
    document.add_heading("Figures", level=1)
    for number in range(1, 21):
        if number <= 17:
            path = ROOT / "outputs" / "figures" / FIGURE_FILES[number]
        else:
            path = (
                ROOT
                / "outputs"
                / "strengthening"
                / "figures"
                / STRENGTHENING_FIGURE_FILES[number]
            )
        if not path.exists():
            raise FileNotFoundError(path)
        paragraph = document.add_paragraph()
        paragraph.alignment = WD_ALIGN_PARAGRAPH.CENTER
        run = paragraph.add_run()
        run.add_picture(str(path), width=Inches(6.35))
        caption = document.add_paragraph(style="Manuscript Caption")
        caption.add_run(f"Figure {number}. ").bold = True
        caption.add_run(legends.get(number, ""))
        if number != 20:
            document.add_page_break()


def add_repository_note(document: Document) -> None:
    document.add_page_break()
    document.add_heading("Reproducibility package", level=1)
    paragraph = document.add_paragraph()
    paragraph.add_run(
        "Analysis code is publicly available at "
    )
    add_hyperlink(
        paragraph,
        REPOSITORY_URL,
        REPOSITORY_URL,
    )
    paragraph.add_run(
        ". Manuscript text, result tables, and figures are retained privately "
        "during preparation. Raw GEO data and multi-gigabyte archival files are "
        "not committed to the code repository."
    )


def main() -> None:
    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    text = MARKDOWN.read_text(encoding="utf-8")
    title = text.splitlines()[0].lstrip("# ").strip()
    legends = extract_legends(text)
    document = Document()
    configure_page(document)
    configure_styles(document)
    add_title_page(document, title)
    parse_body(document, text, title)
    add_figures(document, legends)
    add_repository_note(document)
    document.save(OUTPUT)
    print(f"Wrote: {OUTPUT}")
    print(f"Figures embedded: {len(legends)}")


if __name__ == "__main__":
    main()
