#!/usr/bin/env python3
"""Render REPORT.md and REPORT.svg into REPORT.pdf (< 64 KiB).

Document-generation glue only: performs zero curve arithmetic or research measurement.
Modeled on research/prime_field_xedni_ff_deg2_20261220/render_report.py.
"""
from __future__ import annotations

import html
import re
from pathlib import Path

from reportlab.lib import colors
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle, getSampleStyleSheet
from reportlab.lib.units import mm
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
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
PDF_PATH = ROOT / "REPORT.pdf"

PAGE_W, PAGE_H = A4
MARGIN = 13 * mm
CONTENT_W = PAGE_W - 2 * MARGIN

pdfmetrics.registerFont(TTFont("DejaVu", "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf"))
pdfmetrics.registerFontFamily(
    "DejaVu", normal="DejaVu", bold="DejaVu", italic="DejaVu", boldItalic="DejaVu"
)

styles = getSampleStyleSheet()
BASE = ParagraphStyle(
    "Base", parent=styles["BodyText"], fontName="DejaVu",
    fontSize=7.8, leading=10.5, spaceAfter=3.6, textColor=colors.HexColor("#172033"),
)
H1 = ParagraphStyle(
    "H1", parent=BASE, fontSize=14.0, leading=17.5, spaceBefore=2, spaceAfter=5,
    keepWithNext=True, textColor=colors.HexColor("#0f172a"),
)
H2 = ParagraphStyle(
    "H2", parent=BASE, fontSize=10.8, leading=13.5, spaceBefore=7, spaceAfter=3.5,
    keepWithNext=True, textColor=colors.HexColor("#123d68"),
)
H3 = ParagraphStyle(
    "H3", parent=BASE, fontSize=9.0, leading=11.5, spaceBefore=5, spaceAfter=2.5,
    keepWithNext=True, textColor=colors.HexColor("#155e75"),
)
SMALL = ParagraphStyle("Small", parent=BASE, fontSize=6.6, leading=8.4, spaceAfter=1.5)


def inline(text: str) -> str:
    t = html.escape(text.strip())
    t = re.sub(r"\*\*(.+?)\*\*", r"<b>\1</b>", t)
    t = re.sub(r"`([^`]+)`", r"<font name='DejaVu' color='#0f766e'>\1</font>", t)
    return t


def parse_md(md: str) -> list:
    story = []
    lines = md.splitlines()
    i = 0
    while i < len(lines):
        line = lines[i].rstrip()
        if not line:
            i += 1
            continue
        if line.startswith("# "):
            story.append(Paragraph(inline(line[2:]), H1))
            i += 1
            continue
        if line.startswith("## "):
            story.append(Paragraph(inline(line[3:]), H2))
            i += 1
            continue
        if line.startswith("### "):
            story.append(Paragraph(inline(line[4:]), H3))
            i += 1
            continue
        if line.startswith("|"):
            rows = []
            while i < len(lines) and lines[i].startswith("|"):
                raw = [c.strip() for c in lines[i].strip().strip("|").split("|")]
                if not all(set(c) <= set("-: ") for c in raw):
                    rows.append([Paragraph(inline(c), SMALL) for c in raw])
                i += 1
            if rows:
                ncols = max(len(r) for r in rows)
                col_w = CONTENT_W / ncols
                tbl = Table(rows, colWidths=[col_w] * ncols, repeatRows=1)
                tbl.setStyle(TableStyle([
                    ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#e2e8f0")),
                    ("GRID", (0, 0), (-1, -1), 0.4, colors.HexColor("#cbd5e1")),
                    ("VALIGN", (0, 0), (-1, -1), "TOP"),
                    ("LEFTPADDING", (0, 0), (-1, -1), 4),
                    ("RIGHTPADDING", (0, 0), (-1, -1), 4),
                    ("TOPPADDING", (0, 0), (-1, -1), 2.5),
                    ("BOTTOMPADDING", (0, 0), (-1, -1), 2.5),
                ]))
                story.append(tbl)
                story.append(Spacer(1, 5))
            continue
        if line.startswith("- "):
            story.append(Paragraph("• " + inline(line[2:]), BASE))
            i += 1
            continue
        story.append(Paragraph(inline(line), BASE))
        i += 1
    return story


def main() -> None:
    md = MD_PATH.read_text(encoding="utf-8")
    story = parse_md(md)
    if SVG_PATH.exists():
        drawing = svg2rlg(str(SVG_PATH))
        if drawing is not None and drawing.width > 0:
            scale = CONTENT_W / drawing.width
            drawing.width *= scale
            drawing.height *= scale
            drawing.scale(scale, scale)
            story.append(Spacer(1, 8))
            story.append(drawing)
    doc = BaseDocTemplate(
        str(PDF_PATH), pagesize=A4,
        leftMargin=MARGIN, rightMargin=MARGIN, topMargin=MARGIN, bottomMargin=MARGIN,
        title="PRIME-FIELD-CENTENNIAL-20261222",
    )
    frame = Frame(MARGIN, MARGIN, CONTENT_W, PAGE_H - 2 * MARGIN, id="main")
    doc.addPageTemplates([PageTemplate(id="main", frames=[frame])])
    doc.build(story)
    print(f"Wrote {PDF_PATH} ({PDF_PATH.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
