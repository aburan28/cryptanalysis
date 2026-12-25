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
    "Base", parent=styles["BodyText"], fontName="DejaVu", fontSize=7.8, leading=10.5, spaceAfter=3.6,
    textColor=colors.HexColor("#172033"),
)
H1 = ParagraphStyle(
    "H1", parent=BASE, fontName="DejaVu", fontSize=13.5, leading=17.0, spaceBefore=3, spaceAfter=6,
    keepWithNext=True, textColor=colors.HexColor("#0f172a"),
)
H2 = ParagraphStyle(
    "H2", parent=BASE, fontName="DejaVu", fontSize=10.5, leading=13.2, spaceBefore=7, spaceAfter=3.8,
    keepWithNext=True, textColor=colors.HexColor("#123d68"),
)
H3 = ParagraphStyle(
    "H3", parent=BASE, fontName="DejaVu", fontSize=9.0, leading=11.5, spaceBefore=5, spaceAfter=2.8,
    keepWithNext=True, textColor=colors.HexColor("#155e75"),
)
SMALL = ParagraphStyle("Small", parent=BASE, fontSize=6.6, leading=8.2, spaceAfter=2)
CAPTION = ParagraphStyle("Caption", parent=SMALL, alignment=TA_CENTER, textColor=colors.HexColor("#475569"), spaceBefore=3, spaceAfter=5)


def inline(text: str) -> str:
    text = text.strip()
    text = html.escape(text)
    text = re.sub(r"\*\*(.+?)\*\*", r"<b>\1</b>", text)
    text = re.sub(r"`([^`]+)`", r"<font name='DejaVu' color='#0f172a'>\1</font>", text)
    text = re.sub(r"\[([^\]]+)\]\([^)]+\)", r"\1", text)
    return text


def build_story() -> list:
    md_text = (ROOT / "REPORT.md").read_text(encoding="utf-8")
    story: list = []
    lines = md_text.splitlines()
    i = 0
    while i < len(lines):
        line = lines[i].rstrip()
        if not line:
            i += 1
            continue
        if line.startswith("# "):
            story.append(Paragraph(inline(line[2:]), H1))
            i += 1
        elif line.startswith("## "):
            story.append(Paragraph(inline(line[3:]), H2))
            i += 1
        elif line.startswith("### "):
            story.append(Paragraph(inline(line[4:]), H3))
            i += 1
        elif line.startswith("![") and "REPORT.svg" in line:
            drawing = svg2rlg(str(ROOT / "REPORT.svg"))
            if drawing:
                scale = min(CONTENT_W / drawing.width, 1.0)
                drawing.width *= scale
                drawing.height *= scale
                drawing.scale(scale, scale)
                story.append(Spacer(1, 3))
                story.append(drawing)
                story.append(Paragraph("Figure: Stream A median ops30 scaling across p in {14, 16, 18} bits [pcc:unverified].", CAPTION))
            i += 1
        elif line.startswith("|"):
            rows = []
            while i < len(lines) and lines[i].startswith("|"):
                raw = [c.strip() for c in lines[i].strip().strip("|").split("|")]
                if all(set(c) <= set("-: ") for c in raw):
                    i += 1
                    continue
                rows.append([Paragraph(inline(c), SMALL) for c in raw])
                i += 1
            if rows:
                ncols = len(rows[0])
                widths = [CONTENT_W / ncols] * ncols
                tbl = Table(rows, colWidths=widths, repeatRows=1)
                tbl.setStyle(TableStyle([
                    ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#e2e8f0")),
                    ("GRID", (0, 0), (-1, -1), 0.35, colors.HexColor("#cbd5e1")),
                    ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
                    ("LEFTPADDING", (0, 0), (-1, -1), 3),
                    ("RIGHTPADDING", (0, 0), (-1, -1), 3),
                    ("TOPPADDING", (0, 0), (-1, -1), 2),
                    ("BOTTOMPADDING", (0, 0), (-1, -1), 2),
                ]))
                story.append(tbl)
                story.append(Spacer(1, 4))
        elif line.startswith("- "):
            story.append(Paragraph("&bull; " + inline(line[2:]), BASE))
            i += 1
        elif re.match(r"^\d+\.\s+", line):
            story.append(Paragraph(inline(line), BASE))
            i += 1
        else:
            story.append(Paragraph(inline(line), BASE))
            i += 1
    return story


def main() -> None:
    doc = BaseDocTemplate(str(OUT), pagesize=A4, leftMargin=MARGIN, rightMargin=MARGIN, topMargin=MARGIN, bottomMargin=MARGIN)
    frame = Frame(MARGIN, MARGIN, CONTENT_W, PAGE_H - 2 * MARGIN, id="normal")
    doc.addPageTemplates([PageTemplate(id="main", frames=[frame])])
    doc.build(build_story())
    size = OUT.stat().st_size
    print(f"Wrote {OUT} ({size} bytes)")
    assert size < 65536, f"REPORT.pdf exceeds 64 KiB: {size}"


if __name__ == "__main__":
    main()
