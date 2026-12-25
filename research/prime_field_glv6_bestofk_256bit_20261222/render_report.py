#!/usr/bin/env python3
"""Render REPORT.svg and REPORT.pdf (< 64 KiB each) from results/measurements.json and REPORT.md.

Document-generation glue only: performs zero curve arithmetic or claim validation.
"""
from __future__ import annotations

import html
import json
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
MEAS = json.loads((ROOT / "results" / "measurements.json").read_text(encoding="utf-8"))
SVG_OUT = ROOT / "REPORT.svg"
PDF_OUT = ROOT / "REPORT.pdf"


def render_svg() -> None:
    widths = [16, 64, 256, 1024]
    arms = [
        ("glv6_bestof2_full", "k=2 full", "#64748b"),
        ("glv6_bestof2_fused_1mul", "k=2 fused 1-mul", "#2563eb"),
        ("glv6_bestofk_fused_1mul_k3", "k=3 fused 1-mul", "#dc2626"),
    ]
    lookup = {(r["w"], r["arm"]): r for r in MEAS["pooled"]}

    svg_w, svg_h = 680, 310
    pad_l, pad_r, pad_t, pad_b = 58, 22, 42, 46
    plot_w = svg_w - pad_l - pad_r
    plot_h = svg_h - pad_t - pad_b
    y_min, y_max = 0.80, 1.85

    def y_px(val: float) -> float:
        return pad_t + plot_h * (1.0 - (val - y_min) / (y_max - y_min))

    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{svg_w}" height="{svg_h}" viewBox="0 0 {svg_w} {svg_h}">',
        '<rect width="100%" height="100%" fill="#ffffff"/>',
        f'<text x="{svg_w / 2:.1f}" y="22" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="13" font-weight="bold" fill="#0f172a">GLV6-BESTOFK-256BIT-COST-20261222: Expected Cost Ratio vs glv6_only</text>',
    ]

    for gv in [0.8, 1.0, 1.2, 1.4, 1.6, 1.8]:
        yp = y_px(gv)
        stroke = "#0f172a" if abs(gv - 1.0) < 1e-6 else "#e2e8f0"
        sw = "1.4" if abs(gv - 1.0) < 1e-6 else "0.8"
        dash = ' stroke-dasharray="4,3"' if abs(gv - 1.0) < 1e-6 else ""
        lines.append(f'<line x1="{pad_l}" y1="{yp:.1f}" x2="{svg_w - pad_r}" y2="{yp:.1f}" stroke="{stroke}" stroke-width="{sw}"{dash}/>')
        lines.append(f'<text x="{pad_l - 6}" y="{yp + 3.5:.1f}" text-anchor="end" font-family="DejaVu Sans, sans-serif" font-size="9.5" fill="#475569">{gv:.1f}x</text>')

    group_w = plot_w / len(widths)
    bar_w = 24
    for gi, w in enumerate(widths):
        cx = pad_l + (gi + 0.5) * group_w
        lines.append(f'<text x="{cx:.1f}" y="{svg_h - 24}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="10.5" fill="#0f172a">W = {w}</text>')
        for ai, (arm_key, _lbl, color) in enumerate(arms):
            r = lookup[(w, arm_key)]
            val = r["expected_cost_ratio"]
            lo = r["expected_cost_ci_lo"]
            hi = r["expected_cost_ci_hi"]
            bx = cx + (ai - 1.0) * (bar_w + 6) - bar_w / 2.0
            y0 = y_px(min(max(val, y_min), y_max))
            yb = y_px(y_min)
            lines.append(f'<rect x="{bx:.1f}" y="{y0:.1f}" width="{bar_w}" height="{yb - y0:.1f}" fill="{color}" opacity="0.88" rx="2"/>')
            ex = bx + bar_w / 2.0
            ylo = y_px(min(max(lo, y_min), y_max))
            yhi = y_px(min(max(hi, y_min), y_max))
            lines.append(f'<line x1="{ex:.1f}" y1="{yhi:.1f}" x2="{ex:.1f}" y2="{ylo:.1f}" stroke="#0f172a" stroke-width="1.1"/>')
            lines.append(f'<line x1="{ex - 4:.1f}" y1="{yhi:.1f}" x2="{ex + 4:.1f}" y2="{yhi:.1f}" stroke="#0f172a" stroke-width="1.1"/>')
            lines.append(f'<line x1="{ex - 4:.1f}" y1="{ylo:.1f}" x2="{ex + 4:.1f}" y2="{ylo:.1f}" stroke="#0f172a" stroke-width="1.1"/>')
            lines.append(f'<text x="{ex:.1f}" y="{yhi - 4:.1f}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="8" fill="#1e293b">{val:.2f}x</text>')

    lx = pad_l + 6
    ly = svg_h - 10
    for _arm_key, lbl, color in arms:
        lines.append(f'<rect x="{lx}" y="{ly - 8}" width="10" height="8" fill="{color}" rx="1"/>')
        lines.append(f'<text x="{lx + 14}" y="{ly}" font-family="DejaVu Sans, sans-serif" font-size="9" fill="#334155">{html.escape(lbl)}</text>')
        lx += 120
    lines.append('</svg>')
    SVG_OUT.write_text("\n".join(lines) + "\n", encoding="utf-8")


def inline_md(text: str) -> str:
    text = html.escape(text)
    text = re.sub(r"\*\*([^*]+)\*\*", r"<b>\1</b>", text)
    text = re.sub(r"`([^`]+)`", r"<font name='DejaVu' size='7.2'>\1</font>", text)
    return text


def render_pdf() -> None:
    pdfmetrics.registerFont(TTFont("DejaVu", "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf"))
    pdfmetrics.registerFontFamily("DejaVu", normal="DejaVu", bold="DejaVu", italic="DejaVu", boldItalic="DejaVu")

    styles = getSampleStyleSheet()
    base = ParagraphStyle("Base", parent=styles["BodyText"], fontName="DejaVu", fontSize=7.8, leading=10.4, spaceAfter=3.6, textColor=colors.HexColor("#172033"))
    h1 = ParagraphStyle("H1", parent=base, fontSize=12.5, leading=15.5, spaceBefore=2, spaceAfter=5, textColor=colors.HexColor("#0f172a"))
    h2 = ParagraphStyle("H2", parent=base, fontSize=9.8, leading=12.2, spaceBefore=6, spaceAfter=3, textColor=colors.HexColor("#123d68"))
    tc = ParagraphStyle("TC", parent=base, fontSize=6.2, leading=7.8, spaceAfter=0)

    page_w, page_h = A4
    margin = 12 * mm
    content_w = page_w - 2 * margin
    doc = BaseDocTemplate(str(PDF_OUT), pagesize=A4, leftMargin=margin, rightMargin=margin, topMargin=margin, bottomMargin=margin)
    frame = Frame(margin, margin, content_w, page_h - 2 * margin, id="main")
    doc.addPageTemplates([PageTemplate(id="p", frames=[frame])])

    story = []
    md_lines = (ROOT / "REPORT.md").read_text(encoding="utf-8").splitlines()
    i = 0
    inserted_svg = False
    while i < len(md_lines):
        line = md_lines[i].strip()
        if not line:
            i += 1
            continue
        if line.startswith("# "):
            story.append(Paragraph(inline_md(line[2:]), h1))
            i += 1
            continue
        if line.startswith("## "):
            if line.startswith("## Pooled") and not inserted_svg:
                drawing = svg2rlg(str(SVG_OUT))
                scale = content_w / drawing.width
                drawing.width *= scale
                drawing.height *= scale
                drawing.scale(scale, scale)
                story.append(drawing)
                story.append(Spacer(1, 5))
                inserted_svg = True
            story.append(Paragraph(inline_md(line[3:]), h2))
            i += 1
            continue
        if line.startswith("|"):
            rows = []
            while i < len(md_lines) and md_lines[i].strip().startswith("|"):
                parts = [c.strip() for c in md_lines[i].strip().strip("|").split("|")]
                if not all(set(p) <= {"-", ":", " "} for p in parts):
                    rows.append([Paragraph(inline_md(p), tc) for p in parts])
                i += 1
            if rows:
                ncols = len(rows[0])
                col_w = [content_w * 0.055, content_w * 0.21] + [content_w * 0.735 / (ncols - 2)] * (ncols - 2)
                tbl = Table(rows, colWidths=col_w, repeatRows=1)
                tbl.setStyle(TableStyle([
                    ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#e2e8f0")),
                    ("GRID", (0, 0), (-1, -1), 0.35, colors.HexColor("#cbd5e1")),
                    ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
                    ("LEFTPADDING", (0, 0), (-1, -1), 2.5),
                    ("RIGHTPADDING", (0, 0), (-1, -1), 2.5),
                    ("TOPPADDING", (0, 0), (-1, -1), 2.0),
                    ("BOTTOMPADDING", (0, 0), (-1, -1), 2.0),
                ]))
                story.append(tbl)
                story.append(Spacer(1, 4))
            continue
        if line.startswith("- "):
            story.append(Paragraph("• " + inline_md(line[2:]), base))
            i += 1
            continue
        story.append(Paragraph(inline_md(line), base))
        i += 1

    doc.build(story)


def main() -> None:
    render_svg()
    render_pdf()
    print(f"REPORT.svg: {SVG_OUT.stat().st_size} bytes")
    print(f"REPORT.pdf: {PDF_OUT.stat().st_size} bytes")


if __name__ == "__main__":
    main()
