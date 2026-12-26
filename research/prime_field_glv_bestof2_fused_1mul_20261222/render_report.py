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
    "H1", parent=BASE, fontSize=13.0, leading=16.0, spaceBefore=2, spaceAfter=4, textColor=colors.HexColor("#0f172a")
)
H2 = ParagraphStyle(
    "H2", parent=BASE, fontSize=9.6, leading=12.0, spaceBefore=5, spaceAfter=2.5, textColor=colors.HexColor("#123d68")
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
    p = meas["pooled_24_26"]
    arms = [
        ("full", "#2563eb", p["full_vs_glv6_steps"]["ratio"], p["full_vs_glv6_ops30"]["ratio"], p["full_vs_glv6_wall"]["ratio"]),
        ("fused_1mul", "#0d9488", p["fused_1mul_vs_glv6_steps"]["ratio"], p["fused_1mul_vs_glv6_ops30"]["ratio"], p["fused_1mul_vs_glv6_wall"]["ratio"]),
        ("fused_1mul_k3", "#d97706", p["k3_vs_glv6_steps"]["ratio"], p["k3_vs_glv6_ops30"]["ratio"], p["k3_vs_glv6_wall"]["ratio"]),
    ]

    w, h = 680, 230
    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">',
        '<rect width="100%" height="100%" fill="#ffffff"/>',
        '<text x="340" y="22" font-family="DejaVu Sans, sans-serif" font-size="12.5" font-weight="bold" text-anchor="middle" fill="#0f172a">Pooled 24-26 Bit Ratios vs glv6_only (1.0 = Parity, Lower Is Better) [pcc:unverified]</text>',
    ]

    metrics = [("Steps Ratio", 2), ("ops30 Ratio", 3), ("Wall ns Ratio", 4)]
    y_min, y_max = 0.70, 1.70
    plot_top, plot_bot = 46, 185
    plot_h = plot_bot - plot_top

    def y_of(val: float) -> float:
        return plot_bot - (val - y_min) / (y_max - y_min) * plot_h

    for tick in (0.80, 0.94, 1.00, 1.20, 1.40, 1.60):
        yy = y_of(tick)
        dash = ' stroke-dasharray="4,3"' if tick in (0.94, 1.00) else ""
        col = "#dc2626" if tick == 0.94 else ("#334155" if tick == 1.00 else "#e2e8f0")
        parts.append(f'<line x1="60" y1="{yy:.1f}" x2="650" y2="{yy:.1f}" stroke="{col}" stroke-width="1"{dash}/>')
        parts.append(f'<text x="54" y="{yy + 3:.1f}" font-family="DejaVu Sans, sans-serif" font-size="9" text-anchor="end" fill="#475569">{tick:.2f}</text>')

    group_centers = [165, 355, 545]
    bar_w = 34
    for gi, (mlabel, idx) in enumerate(metrics):
        cx = group_centers[gi]
        parts.append(f'<text x="{cx}" y="203" font-family="DejaVu Sans, sans-serif" font-size="10" font-weight="bold" text-anchor="middle" fill="#1e293b">{mlabel}</text>')
        for ai, (_short, color, *vals) in enumerate(arms):
            val = vals[idx - 2]
            bx = cx - 54 + ai * (bar_w + 4)
            by = y_of(val)
            bh = plot_bot - by
            parts.append(f'<rect x="{bx:.1f}" y="{by:.1f}" width="{bar_w}" height="{bh:.1f}" fill="{color}" rx="2"/>')
            parts.append(f'<text x="{bx + bar_w / 2:.1f}" y="{by - 4:.1f}" font-family="DejaVu Sans, sans-serif" font-size="8" text-anchor="middle" fill="#0f172a">{val:.3f}</text>')

    lx = 120
    for short, color, *_ in arms:
        parts.append(f'<rect x="{lx}" y="213" width="10" height="10" fill="{color}" rx="1"/>')
        parts.append(f'<text x="{lx + 14}" y="222" font-family="DejaVu Sans, sans-serif" font-size="9" fill="#334155">{short}</text>')
        lx += 130
    parts.append('<line x1="515" y1="218" x2="532" y2="218" stroke="#dc2626" stroke-width="1.2" stroke-dasharray="3,2"/>')
    parts.append('<text x="536" y="222" font-family="DejaVu Sans, sans-serif" font-size="9" fill="#dc2626">0.94 step gate</text>')
    parts.append("</svg>")
    OUT_SVG.write_text("\n".join(parts) + "\n", encoding="utf-8")
    print(f"Wrote {OUT_SVG} ({OUT_SVG.stat().st_size} bytes)")


def render_pdf() -> None:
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
                            ("TOPPADDING", (0, 0), (-1, -1), 1.8),
                            ("BOTTOMPADDING", (0, 0), (-1, -1), 1.8),
                            ("LEFTPADDING", (0, 0), (-1, -1), 2.5),
                            ("RIGHTPADDING", (0, 0), (-1, -1), 2.5),
                        ]
                    )
                )
                story.append(tbl)
                story.append(Spacer(1, 3))
        elif ln.startswith("- ") or re.match(r"^\d+\.\s+", ln):
            story.append(Paragraph("• " + fmt(re.sub(r"^(-\s+|\d+\.\s+)", "", ln)), BASE))
            i += 1
        else:
            story.append(Paragraph(fmt(ln), BASE))
            i += 1

    if OUT_SVG.exists():
        drawing = svg2rlg(str(OUT_SVG))
        if drawing is not None:
            scale = min(CONTENT_W / drawing.width, 175 / drawing.height)
            drawing.width *= scale
            drawing.height *= scale
            drawing.scale(scale, scale)
            story.append(Spacer(1, 5))
            story.append(drawing)
            story.append(Paragraph("Figure 1: Pooled 24–26 bit steps, ops30, and wall-clock ns ratios vs 1-mul glv6_only (W=16, n=800 paired solves/arm).", CAPTION))

    doc = BaseDocTemplate(str(OUT_PDF), pagesize=A4, leftMargin=MARGIN, rightMargin=MARGIN, topMargin=MARGIN, bottomMargin=MARGIN)
    frame = Frame(MARGIN, MARGIN, CONTENT_W, PAGE_H - 2 * MARGIN, id="main")
    doc.addPageTemplates([PageTemplate(id="p1", frames=[frame])])
    doc.build(story)
    print(f"Wrote {OUT_PDF} ({OUT_PDF.stat().st_size} bytes)")


def main() -> None:
    render_svg()
    render_pdf()


if __name__ == "__main__":
    main()
