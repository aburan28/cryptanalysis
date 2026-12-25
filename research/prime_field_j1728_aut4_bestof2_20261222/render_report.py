#!/usr/bin/env python3
"""Render REPORT.svg and REPORT.pdf (< 64 KiB) from REPORT.md and results/measurements.json."""
from __future__ import annotations

import html
import json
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
OUT_SVG = ROOT / "REPORT.svg"
OUT_PDF = ROOT / "REPORT.pdf"
PAGE_W, PAGE_H = A4
MARGIN = 12 * mm
CONTENT_W = PAGE_W - 2 * MARGIN

pdfmetrics.registerFont(TTFont("DejaVu", "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf"))
pdfmetrics.registerFontFamily(
    "DejaVu", normal="DejaVu", bold="DejaVu", italic="DejaVu", boldItalic="DejaVu"
)

styles = getSampleStyleSheet()
BASE = ParagraphStyle(
    "Base", parent=styles["BodyText"], fontName="DejaVu", fontSize=7.2, leading=9.6, spaceAfter=3.0
)
H1 = ParagraphStyle(
    "H1", parent=BASE, fontSize=12.5, leading=15.5, spaceBefore=2, spaceAfter=4, textColor=colors.HexColor("#0f172a")
)
H2 = ParagraphStyle(
    "H2", parent=BASE, fontSize=9.4, leading=11.8, spaceBefore=5, spaceAfter=2.5, textColor=colors.HexColor("#123d68")
)
CAPTION = ParagraphStyle(
    "Caption", parent=BASE, fontSize=6.6, alignment=TA_CENTER, textColor=colors.HexColor("#475569"), spaceBefore=2
)


def fmt(text: str) -> str:
    text = html.escape(text.strip())
    text = re.sub(r"\*\*(.+?)\*\*", r"<b>\1</b>", text)
    text = re.sub(r"`([^`]+)`", r"<font name='DejaVu' color='#0f766e'>\1</font>", text)
    return text


def render_svg() -> None:
    meas = json.loads((ROOT / "results" / "measurements.json").read_text(encoding="utf-8"))
    p = meas["pooled_22_24"]
    arms = [
        ("bestof2", "#0d9488", p["bestof2_vs_aut4_steps"]["ratio"], p["bestof2_vs_aut4_ops30"]["ratio"], p["bestof2_vs_aut4_wall"]["ratio"]),
        ("bestof3", "#d97706", p["bestof3_vs_aut4_steps"]["ratio"], p["bestof3_vs_aut4_ops30"]["ratio"], p["bestof3_vs_aut4_wall"]["ratio"]),
    ]

    w, h = 680, 230
    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">',
        '<rect width="100%" height="100%" fill="#ffffff"/>',
        '<text x="340" y="22" font-family="DejaVu Sans, sans-serif" font-size="12.5" font-weight="bold" text-anchor="middle" fill="#0f172a">j=1728 Pooled 22-24 Bit Ratios vs aut4_only (1.0 = Parity) [pcc:unverified]</text>',
    ]

    metrics = [("Steps Ratio", 2), ("ops30 Ratio", 3), ("Wall ns Ratio", 4)]
    y_min, y_max = 0.65, 1.50
    plot_top, plot_bot = 46, 185
    plot_h = plot_bot - plot_top

    def y_of(val: float) -> float:
        return plot_bot - (val - y_min) / (y_max - y_min) * plot_h

    for tick in (0.70, 0.80, 0.94, 1.00, 1.20, 1.40):
        yy = y_of(tick)
        dash = ' stroke-dasharray="4,3"' if tick in (0.94, 1.00) else ""
        col = "#dc2626" if tick == 0.94 else ("#334155" if tick == 1.00 else "#e2e8f0")
        parts.append(f'<line x1="60" y1="{yy:.1f}" x2="650" y2="{yy:.1f}" stroke="{col}" stroke-width="1"{dash}/>')
        parts.append(f'<text x="54" y="{yy + 3:.1f}" font-family="DejaVu Sans, sans-serif" font-size="9" text-anchor="end" fill="#475569">{tick:.2f}</text>')

    group_centers = [170, 360, 550]
    bar_w = 40
    for gi, (mlabel, idx) in enumerate(metrics):
        cx = group_centers[gi]
        parts.append(f'<text x="{cx}" y="203" font-family="DejaVu Sans, sans-serif" font-size="10" font-weight="bold" text-anchor="middle" fill="#1e293b">{mlabel}</text>')
        for ai, (_short, color, *vals) in enumerate(arms):
            val = vals[idx - 2]
            bx = cx - 44 + ai * (bar_w + 8)
            by = y_of(val)
            bh = plot_bot - by
            parts.append(f'<rect x="{bx:.1f}" y="{by:.1f}" width="{bar_w}" height="{bh:.1f}" fill="{color}" rx="2"/>')
            parts.append(f'<text x="{bx + bar_w / 2:.1f}" y="{by - 4:.1f}" font-family="DejaVu Sans, sans-serif" font-size="8.5" font-weight="bold" text-anchor="middle" fill="#0f172a">{val:.3f}x</text>')

    parts.append('<rect x="200" y="213" width="10" height="10" fill="#0d9488"/>')
    parts.append('<text x="214" y="222" font-family="DejaVu Sans, sans-serif" font-size="9" fill="#334155">aut4_bestof2_canon</text>')
    parts.append('<rect x="360" y="213" width="10" height="10" fill="#d97706"/>')
    parts.append('<text x="374" y="222" font-family="DejaVu Sans, sans-serif" font-size="9" fill="#334155">aut4_bestof3_canon</text>')
    parts.append('</svg>\n')
    OUT_SVG.write_text("\n".join(parts), encoding="utf-8")


def render_pdf() -> None:
    md_lines = (ROOT / "REPORT.md").read_text(encoding="utf-8").splitlines()
    story = []
    svg_drawing = svg2rlg(str(OUT_SVG))
    if svg_drawing is not None:
        scale = min(CONTENT_W / svg_drawing.width, 165 / svg_drawing.height)
        svg_drawing.width *= scale
        svg_drawing.height *= scale
        svg_drawing.scale(scale, scale)

    table_buf: list[list[str]] = []

    def flush_table() -> None:
        nonlocal table_buf
        if not table_buf:
            return
        rows = [[Paragraph(fmt(cell), BASE) for cell in r] for r in table_buf]
        ncols = len(rows[0])
        col_w = [CONTENT_W / ncols] * ncols
        t = Table(rows, colWidths=col_w, repeatRows=1)
        t.setStyle(
            TableStyle(
                [
                    ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#e2e8f0")),
                    ("GRID", (0, 0), (-1, -1), 0.3, colors.HexColor("#cbd5e1")),
                    ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
                    ("LEFTPADDING", (0, 0), (-1, -1), 3),
                    ("RIGHTPADDING", (0, 0), (-1, -1), 3),
                    ("TOPPADDING", (0, 0), (-1, -1), 1.5),
                    ("BOTTOMPADDING", (0, 0), (-1, -1), 1.5),
                ]
            )
        )
        story.append(t)
        story.append(Spacer(1, 3))
        table_buf = []

    inserted_chart = False
    for line in md_lines:
        s = line.strip()
        if s.startswith("|") and s.endswith("|"):
            cells = [c.strip() for c in s.strip("|").split("|")]
            if all(set(c) <= set("-: ") for c in cells):
                continue
            table_buf.append(cells)
            continue
        flush_table()
        if not s:
            continue
        if s.startswith("# "):
            story.append(Paragraph(fmt(s[2:]), H1))
        elif s.startswith("## "):
            if "Per-Cell" in s and svg_drawing is not None and not inserted_chart:
                story.append(svg_drawing)
                story.append(Paragraph("Figure 1: Pooled 22-24 bit ratios vs aut4_only (dashed red = 0.94x step gate) [pcc:unverified].", CAPTION))
                story.append(Spacer(1, 4))
                inserted_chart = True
            story.append(Paragraph(fmt(s[3:]), H2))
        elif s.startswith("### "):
            story.append(Paragraph(f"<b>{fmt(s[4:])}</b>", BASE))
        elif s.startswith("- "):
            story.append(Paragraph("• " + fmt(s[2:]), BASE))
        else:
            story.append(Paragraph(fmt(s), BASE))
    flush_table()

    doc = BaseDocTemplate(str(OUT_PDF), pagesize=A4, leftMargin=MARGIN, rightMargin=MARGIN, topMargin=MARGIN, bottomMargin=MARGIN)
    frame = Frame(MARGIN, MARGIN, CONTENT_W, PAGE_H - 2 * MARGIN, id="main")
    doc.addPageTemplates([PageTemplate(id="page", frames=[frame])])
    doc.build(story)


if __name__ == "__main__":
    render_svg()
    render_pdf()
    print(f"REPORT.svg: {OUT_SVG.stat().st_size} bytes")
    print(f"REPORT.pdf: {OUT_PDF.stat().st_size} bytes")
