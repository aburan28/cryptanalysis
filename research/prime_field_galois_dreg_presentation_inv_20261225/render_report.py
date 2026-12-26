#!/usr/bin/env python3
"""Render REPORT.svg and REPORT.pdf (< 64 KiB each) from results/measurements.json and REPORT.md.

Document-generation glue only: performs zero field/curve arithmetic or claim validation.
"""
from __future__ import annotations

import html
import json
import math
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
    svg_w, svg_h = 740, 310
    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{svg_w}" height="{svg_h}" viewBox="0 0 {svg_w} {svg_h}">',
        '<rect width="100%" height="100%" fill="#ffffff"/>',
        f'<text x="{svg_w / 2:.1f}" y="19" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="10.4" font-weight="bold" fill="#0f172a">PRIME-GALOIS-DREG-PRESENTATION-INV-20261225: Binary Galois/Velu F4 &amp; Prime Special-j Invariance</text>',
    ]

    p_y0, p_y1 = 44, 244
    ph = p_y1 - p_y0

    # Panel A: Panel 1B Chained m=3 msolve Peak F4 Cells across 5 Arms (log10)
    ax0, ax1 = 44, 250
    aw = ax1 - ax0
    lines.append(f'<text x="{(ax0 + ax1) / 2:.1f}" y="35" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="8.4" font-weight="bold" fill="#1e293b">A. Binary m=3 Peak F4 Cells (log10)</text>')

    ay_min, ay_max = 7.5, 9.3
    def map_y_a(val: float) -> float:
        lv = max(ay_min, min(ay_max, math.log10(max(val, 1.0))))
        return p_y0 + ph * (1.0 - (lv - ay_min) / (ay_max - ay_min))

    for gv, lbl in [(5e7, "50M"), (1e8, "100M"), (5e8, "500M"), (1e9, "1G")]:
        yp = map_y_a(gv)
        lines.append(f'<line x1="{ax0}" y1="{yp:.1f}" x2="{ax1}" y2="{yp:.1f}" stroke="#e2e8f0" stroke-width="0.9"/>')
        lines.append(f'<text x="{ax0 - 4}" y="{yp + 3:.1f}" text-anchor="end" font-family="DejaVu Sans, sans-serif" font-size="7.0" fill="#475569">{lbl}</text>')

    p1b = [c for c in MEAS["panel1_cell_summaries"] if c["panel"] == "1B"]
    gw = aw / len(p1b)
    bw = 4.8
    arm_cols = ["#16a34a", "#0ea5e9", "#f59e0b", "#dc2626", "#64748b"]
    for ci, row in enumerate(p1b):
        cx = ax0 + (ci + 0.5) * gw
        lbl = f"{row['n']}l{row['l']}"
        lines.append(f'<text x="{cx:.1f}" y="{p_y1 + 11}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="6.8" fill="#0f172a">{lbl}</text>')
        for ai, col in enumerate(arm_cols):
            val = row["mean_peak_cells"][ai]
            bx = cx + (ai - 2.0) * (bw + 0.8) - bw / 2.0
            yt = map_y_a(val)
            lines.append(f'<rect x="{bx:.1f}" y="{yt:.1f}" width="{bw:.1f}" height="{p_y1 - yt:.1f}" fill="{col}" opacity="0.90" rx="0.8"/>')

    # Panel B: Panel 1B UNSAT Peak Cell Ratios vs Source (velu, gl, rnd)
    bx0, bx1 = 290, 492
    bw_tot = bx1 - bx0
    lines.append(f'<text x="{(bx0 + bx1) / 2:.1f}" y="35" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="8.4" font-weight="bold" fill="#1e293b">B. Binary m=3 UNSAT Cell Ratio vs Src</text>')

    by_min, by_max = 0.55, 1.35
    def map_y_b(val: float) -> float:
        cl = max(by_min, min(by_max, val))
        return p_y0 + ph * (1.0 - (cl - by_min) / (by_max - by_min))

    for gv in [0.6, 0.8, 1.0, 1.2]:
        yp = map_y_b(gv)
        col = "#94a3b8" if abs(gv - 1.0) < 1e-6 else "#e2e8f0"
        dash = ' stroke-dasharray="3,2"' if abs(gv - 1.0) < 1e-6 else ""
        lines.append(f'<line x1="{bx0}" y1="{yp:.1f}" x2="{bx1}" y2="{yp:.1f}" stroke="{col}" stroke-width="0.9"{dash}/>')
        lines.append(f'<text x="{bx0 - 4}" y="{yp + 3:.1f}" text-anchor="end" font-family="DejaVu Sans, sans-serif" font-size="7.0" fill="#475569">{gv:.1f}x</text>')

    rgw = bw_tot / len(p1b)
    rbw = 7.2
    y1x = map_y_b(1.0)
    for ci, row in enumerate(p1b):
        cx = bx0 + (ci + 0.5) * rgw
        lbl = f"{row['n']}l{row['l']}"
        lines.append(f'<text x="{cx:.1f}" y="{p_y1 + 11}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="6.8" fill="#0f172a">{lbl}</text>')
        vals = [
            (row["velu_over_src_unsat_cells"], "#dc2626"),
            (row["gl_over_src_unsat_cells"], "#f59e0b"),
            (row["rnd_over_src_unsat_cells"], "#64748b"),
        ]
        for ai, (val, col) in enumerate(vals):
            bx = cx + (ai - 1.0) * (rbw + 1.2) - rbw / 2.0
            yt = map_y_b(val)
            top = min(yt, y1x)
            h = max(2.0, abs(y1x - yt))
            lines.append(f'<rect x="{bx:.1f}" y="{top:.1f}" width="{rbw:.1f}" height="{h:.1f}" fill="{col}" opacity="0.90" rx="0.9"/>')

    # Panel C: Panel 2 Prime-Field Special-j & Velu Peak Cell Ratio vs Generic at |B|=8 (d_solv=16)
    cx0, cx1 = 532, 728
    cw = cx1 - cx0
    lines.append(f'<text x="{(cx0 + cx1) / 2:.1f}" y="35" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="8.4" font-weight="bold" fill="#1e293b">C. F_p |B|=8 Peak Ratio (d_solv=16)</text>')

    cy_min, cy_max = 0.75, 1.15
    def map_y_c(val: float) -> float:
        cl = max(cy_min, min(cy_max, val))
        return p_y0 + ph * (1.0 - (cl - cy_min) / (cy_max - cy_min))

    for gv in [0.80, 0.90, 1.00, 1.10]:
        yp = map_y_c(gv)
        col = "#94a3b8" if abs(gv - 1.0) < 1e-6 else "#e2e8f0"
        dash = ' stroke-dasharray="3,2"' if abs(gv - 1.0) < 1e-6 else ""
        lines.append(f'<line x1="{cx0}" y1="{yp:.1f}" x2="{cx1}" y2="{yp:.1f}" stroke="{col}" stroke-width="0.9"{dash}/>')
        lines.append(f'<text x="{cx0 - 4}" y="{yp + 3:.1f}" text-anchor="end" font-family="DejaVu Sans, sans-serif" font-size="7.0" fill="#475569">{gv:.2f}x</text>')

    p2_b8 = [c for c in MEAS["panel2_cell_summaries"] if c["fb_size"] == 8]
    cgw = cw / len(p2_b8)
    cbw = 10.5
    yc1 = map_y_c(1.0)
    p2_cols = [("#dc2626", 0), ("#2563eb", 1), ("#16a34a", 3), ("#9333ea", 4)]
    for ci, row in enumerate(p2_b8):
        cx = cx0 + (ci + 0.5) * cgw
        lines.append(f'<text x="{cx:.1f}" y="{p_y1 + 11}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="7.2" fill="#0f172a">p={row["p"]}</text>')
        for bi, (col, arm_i) in enumerate(p2_cols):
            val = row["peak_ratio_vs_generic"][arm_i]
            bx = cx + (bi - 1.5) * (cbw + 1.6) - cbw / 2.0
            yt = map_y_c(val)
            top = min(yt, yc1)
            h = max(2.0, abs(yc1 - yt))
            lines.append(f'<rect x="{bx:.1f}" y="{top:.1f}" width="{cbw:.1f}" height="{h:.1f}" fill="{col}" opacity="0.90" rx="1.0"/>')

    # Legends
    leg_a = [("src", "#16a34a"), ("gal", "#0ea5e9"), ("gl", "#f59e0b"), ("velu", "#dc2626"), ("rnd", "#64748b")]
    lx = 46
    for lbl, col in leg_a:
        lines.append(f'<rect x="{lx}" y="272" width="7" height="7" fill="{col}" rx="1"/>')
        lines.append(f'<text x="{lx + 9}" y="279" font-family="DejaVu Sans, sans-serif" font-size="7.0" fill="#334155">{html.escape(lbl)}</text>')
        lx += 40

    leg_b = [("velu/src", "#dc2626"), ("gl/src", "#f59e0b"), ("rnd/src", "#64748b")]
    lx = 292
    for lbl, col in leg_b:
        lines.append(f'<rect x="{lx}" y="272" width="7" height="7" fill="{col}" rx="1"/>')
        lines.append(f'<text x="{lx + 9}" y="279" font-family="DejaVu Sans, sans-serif" font-size="7.0" fill="#334155">{html.escape(lbl)}</text>')
        lx += 66

    leg_c = [("j=0", "#dc2626"), ("j=1728", "#2563eb"), ("Velu3", "#16a34a"), ("Velu5", "#9333ea")]
    lx = 528
    for lbl, col in leg_c:
        lines.append(f'<rect x="{lx}" y="272" width="7" height="7" fill="{col}" rx="1"/>')
        lines.append(f'<text x="{lx + 9}" y="279" font-family="DejaVu Sans, sans-serif" font-size="7.0" fill="#334155">{html.escape(lbl)}</text>')
        lx += 50

    lines.append('<text x="370" y="299" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="7.2" fill="#475569">All numbers [pcc:unverified]. 0/48 Galois d_solv gap; 0/240 DEGENERATE_UNIT; 140/140 Rust/msolve &amp; 180/180 F_p parity; 51 Lean 4 theorems (0 sorry).</text>')
    lines.append("</svg>")
    SVG_OUT.write_text("\n".join(lines) + "\n", encoding="utf-8")


def inline_md(text: str) -> str:
    text = html.escape(text)
    text = re.sub(r"\*\*([^*]+)\*\*", r"<b>\1</b>", text)
    text = re.sub(r"`([^`]+)`", r"<font name='DejaVu' size='5.6'>\1</font>", text)
    return text


def render_pdf() -> None:
    pdfmetrics.registerFont(TTFont("DejaVu", "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf"))
    pdfmetrics.registerFontFamily("DejaVu", normal="DejaVu", bold="DejaVu", italic="DejaVu", boldItalic="DejaVu")

    styles = getSampleStyleSheet()
    base = ParagraphStyle("Base", parent=styles["BodyText"], fontName="DejaVu", fontSize=6.3, leading=8.2, spaceAfter=1.8, textColor=colors.HexColor("#172033"))
    h1 = ParagraphStyle("H1", parent=base, fontSize=9.8, leading=11.8, spaceBefore=1, spaceAfter=2.4, textColor=colors.HexColor("#0f172a"))
    h2 = ParagraphStyle("H2", parent=base, fontSize=8.0, leading=9.8, spaceBefore=3.2, spaceAfter=1.2, textColor=colors.HexColor("#123d68"))
    tc = ParagraphStyle("TC", parent=base, fontSize=4.5, leading=5.5, spaceAfter=0)

    page_w, page_h = A4
    margin = 8.0 * mm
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
            if line.startswith("## 2.") and not inserted_svg:
                drawing = svg2rlg(str(SVG_OUT))
                scale = content_w / drawing.width
                drawing.width *= scale
                drawing.height *= scale
                drawing.scale(scale, scale)
                story.append(drawing)
                story.append(Spacer(1, 2.2))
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
                col_w = [content_w / ncols] * ncols
                tbl = Table(rows, colWidths=col_w, repeatRows=1)
                tbl.setStyle(TableStyle([
                    ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#e2e8f0")),
                    ("GRID", (0, 0), (-1, -1), 0.3, colors.HexColor("#cbd5e1")),
                    ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
                    ("LEFTPADDING", (0, 0), (-1, -1), 1.1),
                    ("RIGHTPADDING", (0, 0), (-1, -1), 1.1),
                    ("TOPPADDING", (0, 0), (-1, -1), 0.9),
                    ("BOTTOMPADDING", (0, 0), (-1, -1), 0.9),
                ]))
                story.append(tbl)
                story.append(Spacer(1, 2.0))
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
    print(f"REPORT.md:  {(ROOT / 'REPORT.md').stat().st_size} bytes")
    print(f"REPORT.svg: {SVG_OUT.stat().st_size} bytes")
    print(f"REPORT.pdf: {PDF_OUT.stat().st_size} bytes")


if __name__ == "__main__":
    main()
