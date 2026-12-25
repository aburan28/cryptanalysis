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
    "Base", parent=styles["BodyText"], fontName="DejaVu", fontSize=7.4, leading=9.8, spaceAfter=3.2, textColor=colors.HexColor("#172033")
)
H1 = ParagraphStyle("H1", parent=BASE, fontSize=13.5, leading=16.5, spaceBefore=2, spaceAfter=5, textColor=colors.HexColor("#0f172a"))
H2 = ParagraphStyle("H2", parent=BASE, fontSize=10.2, leading=12.6, spaceBefore=6, spaceAfter=3, textColor=colors.HexColor("#123d68"))
SMALL = ParagraphStyle("Small", parent=BASE, fontSize=6.1, leading=7.8, spaceAfter=1.2)
CAP = ParagraphStyle("Cap", parent=SMALL, alignment=TA_CENTER, textColor=colors.HexColor("#475569"), spaceBefore=2, spaceAfter=4)


def fmt(text: str) -> str:
    s = html.escape(text.strip())
    s = re.sub(r"\*\*(.+?)\*\*", r"<b>\1</b>", s)
    s = re.sub(r"`([^`]+)`", r"<font name='DejaVu' color='#0f4c81'>\1</font>", s)
    s = re.sub(r"\[([^\]]+)\]\(([^)]+)\)", r"\1", s)
    return s


def build() -> None:
    lines = (ROOT / "REPORT.md").read_text(encoding="utf-8").splitlines()
    story = []
    i = 0
    while i < len(lines):
        ln = lines[i].rstrip()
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
            tbl_lines = []
            while i < len(lines) and lines[i].lstrip().startswith("|"):
                tbl_lines.append(lines[i])
                i += 1
            rows = []
            for r in tbl_lines:
                cells = [c.strip() for c in r.strip().strip("|").split("|")]
                if all(re.fullmatch(r":?-+:?", c) for c in cells):
                    continue
                rows.append([Paragraph(fmt(c), SMALL) for c in cells])
            if rows:
                ncols = len(rows[0])
                col_w = [CONTENT_W / ncols] * ncols
                t = Table(rows, colWidths=col_w, repeatRows=1)
                t.setStyle(TableStyle([
                    ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#e2e8f0")),
                    ("GRID", (0, 0), (-1, -1), 0.35, colors.HexColor("#cbd5e1")),
                    ("TOPPADDING", (0, 0), (-1, -1), 2),
                    ("BOTTOMPADDING", (0, 0), (-1, -1), 2),
                    ("LEFTPADDING", (0, 0), (-1, -1), 3),
                    ("RIGHTPADDING", (0, 0), (-1, -1), 3),
                    ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
                ]))
                story.append(t)
                story.append(Spacer(1, 3))
        else:
            story.append(Paragraph(fmt(ln), BASE))
            i += 1

    drawing = svg2rlg(str(ROOT / "REPORT.svg"))
    if drawing is not None:
        scale = min(CONTENT_W / drawing.width, 62 * mm / drawing.height)
        drawing.width *= scale
        drawing.height *= scale
        drawing.scale(scale, scale)
        story.append(Spacer(1, 4))
        story.append(drawing)
        story.append(Paragraph("Figure 1: Pooled 20–22 bit total_ops30 and wall_ns ratios relative to pure_rho (Stream A + A', n = 128 per arm) [pcc:unverified].", CAP))

    doc = BaseDocTemplate(str(OUT), pagesize=A4, leftMargin=MARGIN, rightMargin=MARGIN, topMargin=MARGIN, bottomMargin=MARGIN)
    frame = Frame(MARGIN, MARGIN, CONTENT_W, PAGE_H - 2 * MARGIN, id="main")
    doc.addPageTemplates([PageTemplate(id="p", frames=[frame])])
    doc.build(story)


if __name__ == "__main__":
    build()
    print(f"Wrote {OUT} ({OUT.stat().st_size} bytes)")
