#!/usr/bin/env python3
"""Render REPORT.md and REPORT.svg into REPORT.pdf (< 64 KiB).

Document-generation glue only: performs zero curve arithmetic or research measurement.
"""
from __future__ import annotations

import html
import re
from pathlib import Path

from reportlab.lib import colors
from reportlab.lib.enums import TA_CENTER
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle, getSampleStyleSheet
from reportlab.lib.units import mm
from reportlab.platypus import (
    BaseDocTemplate,
    Frame,
    PageTemplate,
    Paragraph,
    Spacer,
    Table,
    TableStyle,
)
from svglib.svglib import svg2rlg

ROOT = Path(__file__).resolve().parent
MD_PATH = ROOT / "REPORT.md"
SVG_PATH = ROOT / "REPORT.svg"
OUT_PDF = ROOT / "REPORT.pdf"

PAGE_W, PAGE_H = A4
MARGIN = 12 * mm
CONTENT_W = PAGE_W - 2 * MARGIN

styles = getSampleStyleSheet()
BASE = ParagraphStyle(
    "Base",
    parent=styles["BodyText"],
    fontName="Helvetica",
    fontSize=8.0,
    leading=10.6,
    spaceAfter=3.5,
    textColor=colors.HexColor("#172033"),
)
H1 = ParagraphStyle(
    "H1",
    parent=BASE,
    fontName="Helvetica-Bold",
    fontSize=13.5,
    leading=16.5,
    spaceBefore=2,
    spaceAfter=5,
    textColor=colors.HexColor("#0f172a"),
)
H2 = ParagraphStyle(
    "H2",
    parent=BASE,
    fontName="Helvetica-Bold",
    fontSize=10.5,
    leading=13.0,
    spaceBefore=7,
    spaceAfter=3.5,
    keepWithNext=True,
    textColor=colors.HexColor("#123d68"),
)
H3 = ParagraphStyle(
    "H3",
    parent=BASE,
    fontName="Helvetica-Bold",
    fontSize=9.0,
    leading=11.5,
    spaceBefore=5,
    spaceAfter=2.5,
    keepWithNext=True,
    textColor=colors.HexColor("#155e75"),
)
TBL_CELL = ParagraphStyle("TblCell", parent=BASE, fontSize=6.8, leading=8.5, spaceAfter=0)
TBL_HDR = ParagraphStyle(
    "TblHdr", parent=TBL_CELL, fontName="Helvetica-Bold", textColor=colors.white
)
CAPTION = ParagraphStyle(
    "Caption",
    parent=BASE,
    fontSize=7.2,
    alignment=TA_CENTER,
    textColor=colors.HexColor("#475569"),
    spaceBefore=2,
    spaceAfter=5,
)


def fmt_inline(text: str) -> str:
    s = html.escape(text)
    s = re.sub(r"`([^`]+)`", r'<font name="Courier" size="7.3">\1</font>', s)
    s = re.sub(r"\*\*([^*]+)\*\*", r"<b>\1</b>", s)
    s = re.sub(r"\*([^*]+)\*", r"<i>\1</i>", s)
    return s


def build_table(rows: list[list[str]]) -> Table:
    data = []
    for r_idx, row in enumerate(rows):
        st = TBL_HDR if r_idx == 0 else TBL_CELL
        data.append([Paragraph(fmt_inline(c), st) for c in row])
    ncols = len(rows[0])
    col_w = CONTENT_W / ncols
    tbl = Table(data, colWidths=[col_w] * ncols, repeatRows=1)
    tbl.setStyle(
        TableStyle(
            [
                ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#1e3a5f")),
                ("ROWBACKGROUNDS", (0, 1), (-1, -1), [colors.white, colors.HexColor("#f1f5f9")]),
                ("GRID", (0, 0), (-1, -1), 0.35, colors.HexColor("#cbd5e1")),
                ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
                ("LEFTPADDING", (0, 0), (-1, -1), 3),
                ("RIGHTPADDING", (0, 0), (-1, -1), 3),
                ("TOPPADDING", (0, 0), (-1, -1), 2.5),
                ("BOTTOMPADDING", (0, 0), (-1, -1), 2.5),
            ]
        )
    )
    return tbl


def main() -> None:
    md = MD_PATH.read_text().splitlines()
    story = []
    i = 0
    while i < len(md):
        line = md[i].strip()
        if not line or line == "---":
            i += 1
            continue
        if line.startswith("![") and "REPORT.svg" in line and SVG_PATH.exists():
            drawing = svg2rlg(str(SVG_PATH))
            scale = CONTENT_W / drawing.width
            drawing.width *= scale
            drawing.height *= scale
            drawing.scale(scale, scale)
            story.append(Spacer(1, 3))
            story.append(drawing)
            story.append(Paragraph("Figure 1: Four-panel empirical resolution of LEAD-RHO-best-of-candidates-indegree, LEAD-RHO-correlated-walks-shared-sums, and LEAD-RHO-pool-class-quotient [pcc:unverified].", CAPTION))
            i += 1
            continue
        if line.startswith("# "):
            story.append(Paragraph(fmt_inline(line[2:]), H1))
            i += 1
            continue
        if line.startswith("## "):
            story.append(Paragraph(fmt_inline(line[3:]), H2))
            i += 1
            continue
        if line.startswith("### "):
            story.append(Paragraph(fmt_inline(line[4:]), H3))
            i += 1
            continue
        if line.startswith("|"):
            tbl_lines = []
            while i < len(md) and md[i].strip().startswith("|"):
                tbl_lines.append(md[i].strip())
                i += 1
            rows = []
            for tl in tbl_lines:
                cells = [c.strip() for c in tl.strip("|").split("|")]
                if all(re.fullmatch(r":?-+:?", c) for c in cells):
                    continue
                rows.append(cells)
            if rows:
                story.append(build_table(rows))
                story.append(Spacer(1, 4))
            continue
        if line.startswith("- ") or re.match(r"^\d+\.\s+", line):
            story.append(Paragraph(fmt_inline(line), BASE))
            i += 1
            continue
        story.append(Paragraph(fmt_inline(line), BASE))
        i += 1

    doc = BaseDocTemplate(str(OUT_PDF), pagesize=A4, leftMargin=MARGIN, rightMargin=MARGIN, topMargin=MARGIN, bottomMargin=MARGIN, pageCompression=1)
    frame = Frame(MARGIN, MARGIN, CONTENT_W, PAGE_H - 2 * MARGIN, id="main")
    doc.addPageTemplates([PageTemplate(id="page", frames=[frame])])
    doc.build(story)
    print(f"Wrote {OUT_PDF} ({OUT_PDF.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
