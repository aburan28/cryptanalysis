#!/usr/bin/env python3
"""Render REPORT.md and REPORT.svg into REPORT.pdf (< 64 KiB)."""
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
MARGIN = 13 * mm
CONTENT_W = A4[0] - 2 * MARGIN

pdfmetrics.registerFont(TTFont("DejaVu", "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf"))
pdfmetrics.registerFontFamily(
    "DejaVu", normal="DejaVu", bold="DejaVu", italic="DejaVu", boldItalic="DejaVu"
)

styles = getSampleStyleSheet()
BASE = ParagraphStyle("Base", parent=styles["BodyText"], fontName="DejaVu", fontSize=8.2, leading=11.2, spaceAfter=4.2, textColor=colors.HexColor("#172033"))
H1 = ParagraphStyle("H1", parent=BASE, fontSize=14.2, leading=18.0, spaceBefore=4, spaceAfter=6, keepWithNext=True, textColor=colors.HexColor("#0f172a"))
H2 = ParagraphStyle("H2", parent=BASE, fontSize=11.2, leading=14.2, spaceBefore=8, spaceAfter=4, keepWithNext=True, textColor=colors.HexColor("#123d68"))
SMALL = ParagraphStyle("Small", parent=BASE, fontSize=6.7, leading=8.5, spaceAfter=1.8)


def inline(text: str) -> str:
    escaped = html.escape(text.strip(), quote=False)
    codes: list[str] = []

    def _stash(m: re.Match[str]) -> str:
        idx = len(codes)
        codes.append(f'<font name="DejaVu" color="#7c2d12">{m.group(1)}</font>')
        return f"\x00CODE{idx}\x00"

    escaped = re.sub(r"`([^`]+)`", _stash, escaped)
    escaped = re.sub(r"\*\*([^*]+)\*\*", r"<b>\1</b>", escaped)
    escaped = re.sub(r"(?<!\*)\*([^*]+)\*(?!\*)", r"<i>\1</i>", escaped)
    for idx, frag in enumerate(codes):
        escaped = escaped.replace(f"\x00CODE{idx}\x00", frag)
    return escaped


def table_flow(rows: list[list[str]]) -> Table:
    ncols = len(rows[0])
    widths = [CONTENT_W / ncols] * ncols
    data = []
    for ridx, row in enumerate(rows):
        style = ParagraphStyle(
            f"Cell{ridx}",
            parent=SMALL,
            fontName="DejaVu",
            textColor=colors.white if ridx == 0 else colors.HexColor("#172033"),
        )
        data.append([Paragraph(inline(cell), style) for cell in row])
    tbl = Table(data, colWidths=widths, repeatRows=1, hAlign="LEFT", splitByRow=1)
    tbl.setStyle(
        TableStyle([
            ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#1e496f")),
            ("GRID", (0, 0), (-1, -1), 0.35, colors.HexColor("#94a3b8")),
            ("VALIGN", (0, 0), (-1, -1), "TOP"),
            ("LEFTPADDING", (0, 0), (-1, -1), 2.2),
            ("RIGHTPADDING", (0, 0), (-1, -1), 2.2),
            ("TOPPADDING", (0, 0), (-1, -1), 2.2),
            ("BOTTOMPADDING", (0, 0), (-1, -1), 2.2),
            ("ROWBACKGROUNDS", (0, 1), (-1, -1), [colors.white, colors.HexColor("#f1f5f9")]),
        ])
    )
    return tbl


def markdown_flow(path: Path) -> list:
    lines = path.read_text(encoding="utf-8").splitlines()
    flow: list = []
    i = 0
    while i < len(lines):
        line = lines[i]
        if not line.strip():
            i += 1
            continue
        if line.startswith("|"):
            raw = []
            while i < len(lines) and lines[i].startswith("|"):
                raw.append(lines[i])
                i += 1
            rows = []
            for ridx, item in enumerate(raw):
                cells = [c.strip() for c in item.strip().strip("|").split("|")]
                if ridx == 1 and all(re.fullmatch(r":?-{3,}:?", c or "---") for c in cells):
                    continue
                rows.append(cells)
            if rows and all(len(r) == len(rows[0]) for r in rows):
                flow.append(table_flow(rows))
                flow.append(Spacer(1, 5))
            continue
        heading = re.match(r"^(#{1,2})\s+(.*)", line)
        if heading:
            flow.append(Paragraph(inline(heading.group(2)), {1: H1, 2: H2}[len(heading.group(1))]))
            i += 1
            continue
        item = re.match(r"^\s*(?:[-*]|\d+\.)\s+(.*)", line)
        if item:
            bullet = "•" if not re.match(r"^\s*\d+\.", line) else line.strip().split()[0]
            flow.append(Paragraph(inline(item.group(1)), BASE, bulletText=bullet))
            i += 1
            continue
        para = [line.strip()]
        i += 1
        while i < len(lines) and lines[i].strip() and not lines[i].startswith(("#", "|")):
            para.append(lines[i].strip())
            i += 1
        flow.append(Paragraph(inline(" ".join(para)), BASE))
    return flow


def footer(canvas, doc):
    canvas.saveState()
    canvas.setFont("DejaVu", 6.8)
    canvas.setFillColor(colors.HexColor("#64748b"))
    canvas.drawString(MARGIN, 7 * mm, "KANGAROO-INTERVAL-CROSSOVER-20261222 · 2026-12-22 [pcc:unverified]")
    canvas.drawRightString(A4[0] - MARGIN, 7 * mm, f"page {doc.page}")
    canvas.restoreState()


def _unify_fonts(node) -> None:
    if hasattr(node, "fontName"):
        node.fontName = "DejaVu"
    for child in getattr(node, "contents", []) or []:
        _unify_fonts(child)


def build() -> None:
    doc = BaseDocTemplate(
        str(OUT),
        pagesize=A4,
        pageCompression=1,
        leftMargin=MARGIN,
        rightMargin=MARGIN,
        topMargin=11 * mm,
        bottomMargin=12 * mm,
        title="KANGAROO-INTERVAL-CROSSOVER-20261222",
        author="Isogeny Labs cryptanalysis research",
    )
    frame = Frame(doc.leftMargin, doc.bottomMargin, doc.width, doc.height, id="main")
    doc.addPageTemplates([PageTemplate(id="report", frames=[frame], onPage=footer)])
    story = markdown_flow(ROOT / "REPORT.md")
    story.append(PageBreak())
    story.append(Paragraph("Pooled Crossover Curve and Setup Cost Amortization", H1))
    drawing = svg2rlg(str(ROOT / "REPORT.svg"))
    _unify_fonts(drawing)
    scale = min(doc.width / drawing.width, 220 * mm / drawing.height)
    drawing.width *= scale
    drawing.height *= scale
    drawing.scale(scale, scale)
    story.append(drawing)
    doc.build(story)
    size = OUT.stat().st_size
    print(f"Wrote {OUT} ({size} bytes)")
    if size >= 65536:
        raise SystemExit(f"REPORT.pdf exceeds 64 KiB limit: {size} bytes")


if __name__ == "__main__":
    build()
