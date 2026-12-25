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
MARGIN = 12 * mm
CONTENT_W = PAGE_W - 2 * MARGIN

pdfmetrics.registerFont(TTFont("DejaVu", "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf"))
pdfmetrics.registerFontFamily(
    "DejaVu", normal="DejaVu", bold="DejaVu", italic="DejaVu", boldItalic="DejaVu"
)

styles = getSampleStyleSheet()
BASE = ParagraphStyle(
    "Base", parent=styles["BodyText"], fontName="DejaVu", fontSize=7.4, leading=10.0, spaceAfter=3.5
)
H1 = ParagraphStyle(
    "H1", parent=BASE, fontSize=13.5, leading=16.5, spaceBefore=2, spaceAfter=5, textColor=colors.HexColor("#0f172a")
)
H2 = ParagraphStyle(
    "H2", parent=BASE, fontSize=10.0, leading=12.5, spaceBefore=6, spaceAfter=3, textColor=colors.HexColor("#123d68")
)
CAPTION = ParagraphStyle(
    "Caption", parent=BASE, fontSize=6.8, alignment=TA_CENTER, textColor=colors.HexColor("#475569"), spaceBefore=2
)


def fmt(text: str) -> str:
    text = html.escape(text.strip())
    text = re.sub(r"\*\*(.+?)\*\*", r"<b>\1</b>", text)
    text = re.sub(r"`([^`]+)`", r"<font name='DejaVu' color='#0f766e'>\1</font>", text)
    return text


def main() -> None:
    story = []
    lines = (ROOT / "REPORT.md").read_text(encoding="utf-8").splitlines()
    i = 0
    while i < len(lines):
        ln = lines[i].strip()
        if not ln:
            i += 1
            continue
        if ln.startswith("# "):
            story.append(Paragraph(fmt(ln[2:]), H1))
            i += 1
        elif ln.startswith("## "):
            story.append(Paragraph(fmt(ln[3:]), H2))
            i += 1
        elif ln.startswith("|"):
            rows = []
            while i < len(lines) and lines[i].strip().startswith("|"):
                parts = [c.strip() for c in lines[i].strip().strip("|").split("|")]
                if not all(set(c) <= set("-: ") for c in parts):
                    rows.append([Paragraph(fmt(c), BASE) for c in parts])
                i += 1
            if rows:
                ncols = len(rows[0])
                col_w = [CONTENT_W / ncols] * ncols
                tbl = Table(rows, colWidths=col_w, repeatRows=1)
                tbl.setStyle(
                    TableStyle(
                        [
                            ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#e2e8f0")),
                            ("GRID", (0, 0), (-1, -1), 0.35, colors.HexColor("#cbd5e1")),
                            ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
                            ("TOPPADDING", (0, 0), (-1, -1), 2),
                            ("BOTTOMPADDING", (0, 0), (-1, -1), 2),
                            ("LEFTPADDING", (0, 0), (-1, -1), 3),
                            ("RIGHTPADDING", (0, 0), (-1, -1), 3),
                        ]
                    )
                )
                story.append(tbl)
                story.append(Spacer(1, 4))
        elif ln.startswith("- "):
            story.append(Paragraph("• " + fmt(ln[2:]), BASE))
            i += 1
        else:
            story.append(Paragraph(fmt(ln), BASE))
            i += 1

    svg_path = ROOT / "REPORT.svg"
    if svg_path.exists():
        drawing = svg2rlg(str(svg_path))
        if drawing is not None:
            scale = min(CONTENT_W / drawing.width, 190 / drawing.height)
            drawing.width *= scale
            drawing.height *= scale
            drawing.scale(scale, scale)
            story.append(Spacer(1, 6))
            story.append(drawing)
            story.append(Paragraph("Figure 1: Mean steps/sqrt(n) across 16–22 bit j=0 curves (W=16, 5 arms).", CAPTION))

    doc = BaseDocTemplate(str(OUT), pagesize=A4, leftMargin=MARGIN, rightMargin=MARGIN, topMargin=MARGIN, bottomMargin=MARGIN)
    frame = Frame(MARGIN, MARGIN, CONTENT_W, PAGE_H - 2 * MARGIN, id="main")
    doc.addPageTemplates([PageTemplate(id="p1", frames=[frame])])
    doc.build(story)
    print(f"Wrote {OUT} ({OUT.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
