#!/usr/bin/env python3
"""Render REPORT.md and REPORT.svg into REPORT.pdf (< 64 KiB)."""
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
    Paragraph,
    PageTemplate,
    Spacer,
    Table,
    TableStyle,
)
from svglib.svglib import svg2rlg

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "REPORT.pdf"
PAGE_W, PAGE_H = A4
MARGIN = 12 * mm
CONTENT_W = PAGE_W - 2 * MARGIN

pdfmetrics.registerFont(TTFont("DejaVu", "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf"))
styles = getSampleStyleSheet()
BASE = ParagraphStyle("Base", parent=styles["BodyText"], fontName="DejaVu", fontSize=7.4, leading=9.8, spaceAfter=3.2)
H1 = ParagraphStyle("H1", parent=BASE, fontSize=13.0, leading=16.0, spaceAfter=5, textColor=colors.HexColor("#0f172a"))
H2 = ParagraphStyle("H2", parent=BASE, fontSize=9.8, leading=12.4, spaceBefore=6, spaceAfter=3, textColor=colors.HexColor("#123d68"))
SMALL = ParagraphStyle("Small", parent=BASE, fontSize=5.8, leading=7.2, spaceAfter=1.2)
CAPTION = ParagraphStyle("Caption", parent=SMALL, alignment=TA_CENTER, textColor=colors.HexColor("#475569"))


def fmt_inline(text: str) -> str:
    esc = html.escape(text)
    esc = re.sub(r"\*\*(.+?)\*\*", r"<b>\1</b>", esc)
    esc = re.sub(r"`([^`]+)`", r"<font face='DejaVu' color='#0f172a'>\1</font>", esc)
    return esc


def build() -> None:
    doc = BaseDocTemplate(str(OUT), pagesize=A4, leftMargin=MARGIN, rightMargin=MARGIN, topMargin=MARGIN, bottomMargin=MARGIN)
    frame = Frame(MARGIN, MARGIN, CONTENT_W, PAGE_H - 2 * MARGIN, id="main")
    doc.addPageTemplates([PageTemplate(id="p", frames=[frame])])

    story = []
    svg_path = ROOT / "REPORT.svg"
    lines = (ROOT / "REPORT.md").read_text(encoding="utf-8").splitlines()
    i = 0
    table_inserted = False
    while i < len(lines):
        line = lines[i].rstrip()
        if not line:
            i += 1
            continue
        if line.startswith("# "):
            story.append(Paragraph(fmt_inline(line[2:]), H1))
            if not table_inserted and svg_path.exists():
                drawing = svg2rlg(str(svg_path))
                if drawing and drawing.width:
                    scale = min(CONTENT_W / drawing.width, 1.0)
                    drawing.width *= scale
                    drawing.height *= scale
                    drawing.scale(scale, scale)
                    story.append(drawing)
                    story.append(Paragraph("Figure 1: Frozen p=20 bit ratios vs fb_random across Stream A and Stream A'.", CAPTION))
                    story.append(Spacer(1, 4))
                table_inserted = True
            i += 1
            continue
        if line.startswith("## "):
            story.append(Paragraph(fmt_inline(line[3:]), H2))
            i += 1
            continue
        if line.startswith("|"):
            rows = []
            while i < len(lines) and lines[i].startswith("|"):
                cells = [c.strip() for c in lines[i].strip("|").split("|")]
                if not all(re.fullmatch(r"[:\- ]+", c) for c in cells):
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
                    ("LEFTPADDING", (0, 0), (-1, -1), 2.5),
                    ("RIGHTPADDING", (0, 0), (-1, -1), 2.5),
                    ("TOPPADDING", (0, 0), (-1, -1), 2.0),
                    ("BOTTOMPADDING", (0, 0), (-1, -1), 2.0),
                ]))
                story.append(t)
                story.append(Spacer(1, 4))
            continue
        if line.startswith("- "):
            story.append(Paragraph("• " + fmt_inline(line[2:]), BASE))
            i += 1
            continue
        story.append(Paragraph(fmt_inline(line), BASE))
        i += 1

    doc.build(story)
    print(f"Wrote {OUT} ({OUT.stat().st_size} bytes)")


if __name__ == "__main__":
    build()
