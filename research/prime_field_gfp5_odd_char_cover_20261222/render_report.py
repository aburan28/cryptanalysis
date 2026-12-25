#!/usr/bin/env python3
"""Render REPORT.md and REPORT.svg into REPORT.pdf (< 64 KiB).

Document-generation glue only: performs zero curve arithmetic, research
measurement, or claim validation. Requires reportlab and svglib.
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
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.platypus import (
    BaseDocTemplate,
    Frame,
    PageBreak,
    PageTemplate,
    Paragraph,
    Spacer,
    Table,
    TableStyle,
)
from svglib.svglib import svg2rlg

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "REPORT.pdf"
PAGE_W, PAGE_H = A4
MARGIN = 13 * mm
CONTENT_W = PAGE_W - 2 * MARGIN

pdfmetrics.registerFont(TTFont("DejaVu", "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf"))
pdfmetrics.registerFontFamily(
    "DejaVu", normal="DejaVu", bold="DejaVu", italic="DejaVu", boldItalic="DejaVu"
)

styles = getSampleStyleSheet()
BASE = ParagraphStyle(
    "Base",
    parent=styles["BodyText"],
    fontName="DejaVu",
    fontSize=8.0,
    leading=10.8,
    spaceAfter=4.0,
    textColor=colors.HexColor("#172033"),
)
H1 = ParagraphStyle(
    "H1", parent=BASE, fontSize=14.0, leading=17.5, spaceBefore=3, spaceAfter=6,
    keepWithNext=True, textColor=colors.HexColor("#0f172a"),
)
H2 = ParagraphStyle(
    "H2", parent=BASE, fontSize=10.8, leading=13.5, spaceBefore=7, spaceAfter=4,
    keepWithNext=True, textColor=colors.HexColor("#123d68"),
)
H3 = ParagraphStyle(
    "H3", parent=BASE, fontSize=9.2, leading=11.5, spaceBefore=5, spaceAfter=3,
    keepWithNext=True, textColor=colors.HexColor("#155e75"),
)
SMALL = ParagraphStyle("Small", parent=BASE, fontSize=6.8, leading=8.6, spaceAfter=2)
CAPTION = ParagraphStyle(
    "Caption", parent=SMALL, alignment=TA_CENTER, textColor=colors.HexColor("#475569"),
    spaceBefore=4, spaceAfter=5,
)


def fmt_inline(text: str) -> str:
    s = html.escape(text.strip())
    s = re.sub(r"\*\*([^*]+)\*\*", r"<b>\1</b>", s)
    s = re.sub(r"`([^`]+)`", r"<font name='DejaVu' color='#0f172a'>\1</font>", s)
    return s


def parse_md(md_text: str):
    story = []
    lines = md_text.splitlines()
    i = 0
    while i < len(lines):
        line = lines[i].rstrip()
        if not line.strip():
            i += 1
            continue
        if line.startswith("# "):
            story.append(Paragraph(fmt_inline(line[2:]), H1))
            i += 1
        elif line.startswith("## "):
            story.append(Paragraph(fmt_inline(line[3:]), H2))
            i += 1
        elif line.startswith("### "):
            story.append(Paragraph(fmt_inline(line[4:]), H3))
            i += 1
        elif line.startswith("|"):
            rows = []
            while i < len(lines) and lines[i].strip().startswith("|"):
                cells = [c.strip() for c in lines[i].strip().strip("|").split("|")]
                if not all(re.fullmatch(r":?-+:?", c) for c in cells):
                    rows.append([Paragraph(fmt_inline(c), SMALL) for c in cells])
                i += 1
            if rows:
                ncols = len(rows[0])
                col_w = CONTENT_W / ncols
                t = Table(rows, colWidths=[col_w] * ncols, repeatRows=1)
                t.setStyle(TableStyle([
                    ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#e2e8f0")),
                    ("GRID", (0, 0), (-1, -1), 0.35, colors.HexColor("#cbd5e1")),
                    ("VALIGN", (0, 0), (-1, -1), "TOP"),
                    ("LEFTPADDING", (0, 0), (-1, -1), 3.5),
                    ("RIGHTPADDING", (0, 0), (-1, -1), 3.5),
                    ("TOPPADDING", (0, 0), (-1, -1), 2.5),
                    ("BOTTOMPADDING", (0, 0), (-1, -1), 2.5),
                ]))
                story.append(t)
                story.append(Spacer(1, 5))
        elif re.match(r"^(\d+\.|-)\s+", line):
            story.append(Paragraph("• " + fmt_inline(re.sub(r"^(\d+\.|-)\s+", "", line)), BASE))
            i += 1
        else:
            story.append(Paragraph(fmt_inline(line), BASE))
            i += 1
    return story


def main() -> None:
    md_text = (ROOT / "REPORT.md").read_text(encoding="utf-8")
    doc = BaseDocTemplate(
        str(OUT), pagesize=A4,
        leftMargin=MARGIN, rightMargin=MARGIN, topMargin=MARGIN, bottomMargin=MARGIN,
    )
    frame = Frame(MARGIN, MARGIN, CONTENT_W, PAGE_H - 2 * MARGIN, id="main")
    doc.addPageTemplates([PageTemplate(id="p", frames=[frame])])

    story = parse_md(md_text)
    svg_path = ROOT / "REPORT.svg"
    if svg_path.exists():
        drawing = svg2rlg(str(svg_path))
        if drawing is not None:
            scale = min(CONTENT_W / drawing.width, 90 * mm / drawing.height)
            drawing.width *= scale
            drawing.height *= scale
            drawing.scale(scale, scale)
            story.append(Spacer(1, 6))
            story.append(drawing)
            story.append(Paragraph(
                "Figure 1: Cold S4/S5 IC vs cyclefree_pollard_rho F_p FPM ratio (left) and "
                "Weil-restriction floor / Part C cost-bit comparison (right) [pcc:unverified].",
                CAPTION,
            ))
    doc.build(story)
    print(f"Wrote {OUT} ({OUT.stat().st_size} bytes), SVG ({svg_path.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
