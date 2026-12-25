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
        f'<text x="{svg_w / 2:.1f}" y="19" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="10.8" font-weight="bold" fill="#0f172a">BIN-QUADRATISED-CHAIN-CLOSURE-20261225: 4-Arm Closure Degree, MutantXL ops_xor &amp; msolve F4 Matrix Cells</text>',
    ]

    p_y0, p_y1 = 44, 246
    ph = p_y1 - p_y0

    # Panel A: Panel 2 Exact Term Ratio (arm3 mu=e2 / arm2 w=xa*xb) across n=13..19
    ax0, ax1 = 42, 232
    aw = ax1 - ax0
    lines.append(f'<text x="{(ax0 + ax1) / 2:.1f}" y="35" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="8.6" font-weight="bold" fill="#1e293b">A. Term Inflation: mu=e2 / w</text>')

    def map_y_tr(v: float) -> float:
        cl = max(0.95, min(1.62, v))
        return p_y0 + ph * (1.0 - (cl - 0.95) / 0.67)

    for gv in [1.0, 1.2, 1.4, 1.6]:
        yp = map_y_tr(gv)
        col = "#94a3b8" if abs(gv - 1.0) < 1e-6 else "#e2e8f0"
        dash = ' stroke-dasharray="3,2"' if abs(gv - 1.0) < 1e-6 else ""
        lines.append(f'<line x1="{ax0}" y1="{yp:.1f}" x2="{ax1}" y2="{yp:.1f}" stroke="{col}" stroke-width="0.9"{dash}/>')
        lines.append(f'<text x="{ax0 - 4}" y="{yp + 3:.1f}" text-anchor="end" font-family="DejaVu Sans, sans-serif" font-size="7.4" fill="#475569">{gv:.1f}x</text>')

    p2 = MEAS["panel2_rows"]
    ns = [13, 15, 17, 19]
    gw = aw / len(ns)
    bw = 13.0
    for ni, n in enumerate(ns):
        cx = ax0 + (ni + 0.5) * gw
        lines.append(f'<text x="{cx:.1f}" y="{p_y1 + 12}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="7.8" fill="#0f172a">n={n}</text>')
        m3_vals = [r["terms_ratio_mu_over_w"] for r in p2 if r["n"] == n and r["m"] == 3]
        m4_vals = [r["terms_ratio_mu_over_w"] for r in p2 if r["n"] == n and r["m"] == 4]
        for bi, (val, col) in enumerate([(sum(m3_vals) / len(m3_vals), "#dc2626"), (sum(m4_vals) / len(m4_vals), "#f97316")]):
            bx = cx + (bi - 0.5) * (bw + 3.0) - bw / 2.0
            yt = map_y_tr(val)
            lines.append(f'<rect x="{bx:.1f}" y="{yt:.1f}" width="{bw:.1f}" height="{p_y1 - yt:.1f}" fill="{col}" opacity="0.90" rx="1.1"/>')
            lines.append(f'<text x="{bx + bw / 2:.1f}" y="{yt - 2.5:.1f}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="6.4" fill="#334155">{val:.2f}</text>')

    # Panel B: Panel 3 Rust MutantXL ops_xor ratio (arm3/arm2 and arm4/arm1) at tied D_close
    bx0, bx1 = 278, 488
    bw_tot = bx1 - bx0
    lines.append(f'<text x="{(bx0 + bx1) / 2:.1f}" y="35" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="8.6" font-weight="bold" fill="#1e293b">B. Rust MutantXL ops_xor Ratio (log)</text>')

    by_min, by_max = -0.25, 1.15
    def map_y_r(val: float) -> float:
        lv = max(by_min, min(by_max, math.log10(max(val, 0.1))))
        return p_y0 + ph * (1.0 - (lv - by_min) / (by_max - by_min))

    for gv, lbl in [(1.0, "1x"), (2.0, "2x"), (5.0, "5x"), (10.0, "10x")]:
        yp = map_y_r(gv)
        col = "#94a3b8" if abs(gv - 1.0) < 1e-6 else "#e2e8f0"
        dash = ' stroke-dasharray="3,2"' if abs(gv - 1.0) < 1e-6 else ""
        lines.append(f'<line x1="{bx0}" y1="{yp:.1f}" x2="{bx1}" y2="{yp:.1f}" stroke="{col}" stroke-width="0.9"{dash}/>')
        lines.append(f'<text x="{bx0 - 4}" y="{yp + 3:.1f}" text-anchor="end" font-family="DejaVu Sans, sans-serif" font-size="7.4" fill="#475569">{lbl}</text>')

    p3 = MEAS["panel3_cell_summaries"]
    p3_labels = ["13a0", "13a1", "15", "17", "19", "11m4"]
    rgw = bw_tot / len(p3)
    rbw = 10.5
    y1x = map_y_r(1.0)
    for ci, (row, lbl) in enumerate(zip(p3, p3_labels)):
        cx = bx0 + (ci + 0.5) * rgw
        lines.append(f'<text x="{cx:.1f}" y="{p_y1 + 12}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="7.2" fill="#0f172a">{lbl}</text>')
        for ai, (val, col) in enumerate([(row["ops_ratio_arm3_over_arm2"], "#dc2626"), (row["ops_ratio_arm4_over_arm1"], "#2563eb")]):
            bx = cx + (ai - 0.5) * (rbw + 2.0) - rbw / 2.0
            yt = map_y_r(val)
            top = min(yt, y1x)
            h = max(2.0, abs(y1x - yt))
            lines.append(f'<rect x="{bx:.1f}" y="{top:.1f}" width="{rbw:.1f}" height="{h:.1f}" fill="{col}" opacity="0.90" rx="1.1"/>')

    # Panel C: Panel 4 msolve Boolean F4 Peak Matrix Cells across l=3, l=4, m=4 (log10)
    cx0, cx1 = 534, 728
    cw = cx1 - cx0
    lines.append(f'<text x="{(cx0 + cx1) / 2:.1f}" y="35" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="8.6" font-weight="bold" fill="#1e293b">C. msolve F4 Peak Cells (log10)</text>')

    cy_min, cy_max = 6.0, 9.9
    def map_y_c(val: float) -> float:
        lv = max(cy_min, min(cy_max, math.log10(max(val, 1.0))))
        return p_y0 + ph * (1.0 - (lv - cy_min) / (cy_max - cy_min))

    for gv, lbl in [(1e6, "1M"), (1e7, "10M"), (1e8, "100M"), (1e9, "1G"), (5e9, "5G")]:
        yp = map_y_c(gv)
        lines.append(f'<line x1="{cx0}" y1="{yp:.1f}" x2="{cx1}" y2="{yp:.1f}" stroke="#e2e8f0" stroke-width="0.9"/>')
        lines.append(f'<text x="{cx0 - 4}" y="{yp + 3:.1f}" text-anchor="end" font-family="DejaVu Sans, sans-serif" font-size="7.2" fill="#475569">{lbl}</text>')

    p4_map = {r["cell"]: r for r in MEAS["panel4_cell_summaries"]}
    c_cells = [
        ("n13-m3-l3-a0", "13l3"),
        ("n19-m3-l3-a0", "19l3"),
        ("n13-m3-l4-a0", "13l4"),
        ("n15-m3-l4-a0", "15l4"),
        ("n13-m4-l2-a0", "13m4"),
    ]
    cgw = cw / len(c_cells)
    cbw = 7.0
    arm_cols = ["#16a34a", "#0ea5e9", "#dc2626", "#2563eb"]
    for ci, (ck, lbl) in enumerate(c_cells):
        cx = cx0 + (ci + 0.5) * cgw
        lines.append(f'<text x="{cx:.1f}" y="{p_y1 + 12}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="7.2" fill="#0f172a">{lbl}</text>')
        row = p4_map[ck]
        for ai, col in enumerate(arm_cols):
            val = row["mean_peak_cells"][ai]
            bx = cx + (ai - 1.5) * (cbw + 1.2) - cbw / 2.0
            yt = map_y_c(val)
            lines.append(f'<rect x="{bx:.1f}" y="{yt:.1f}" width="{cbw:.1f}" height="{p_y1 - yt:.1f}" fill="{col}" opacity="0.90" rx="1.0"/>')

    # Legends
    leg_a = [("m=3 mean", "#dc2626"), ("m=4 mean", "#f97316")]
    lx = 48
    for lbl, col in leg_a:
        lines.append(f'<rect x="{lx}" y="274" width="8" height="7" fill="{col}" rx="1"/>')
        lines.append(f'<text x="{lx + 11}" y="281" font-family="DejaVu Sans, sans-serif" font-size="7.3" fill="#334155">{html.escape(lbl)}</text>')
        lx += 74

    leg_b = [("arm3/arm2 (mu/w)", "#dc2626"), ("arm4/arm1 (trace/S3)", "#2563eb")]
    lx = 274
    for lbl, col in leg_b:
        lines.append(f'<rect x="{lx}" y="274" width="8" height="7" fill="{col}" rx="1"/>')
        lines.append(f'<text x="{lx + 11}" y="281" font-family="DejaVu Sans, sans-serif" font-size="7.3" fill="#334155">{html.escape(lbl)}</text>')
        lx += 108

    leg_c = [("arm1 S3", "#16a34a"), ("arm2 w", "#0ea5e9"), ("arm3 mu", "#dc2626"), ("arm4 tr", "#2563eb")]
    lx = 524
    for lbl, col in leg_c:
        lines.append(f'<rect x="{lx}" y="274" width="7" height="7" fill="{col}" rx="1"/>')
        lines.append(f'<text x="{lx + 9}" y="281" font-family="DejaVu Sans, sans-serif" font-size="7.1" fill="#334155">{html.escape(lbl)}</text>')
        lx += 52

    lines.append('<text x="370" y="300" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="7.3" fill="#475569">All numbers [pcc:unverified]. 0/36 Rust D_close wins &amp; 0/51 msolve F4-deg wins for mu=e2 vs w; 19/19 SAT witness equality; 50 Lean 4 theorems (0 sorry).</text>')
    lines.append("</svg>")
    SVG_OUT.write_text("\n".join(lines) + "\n", encoding="utf-8")


def inline_md(text: str) -> str:
    text = html.escape(text)
    text = re.sub(r"\*\*([^*]+)\*\*", r"<b>\1</b>", text)
    text = re.sub(r"`([^`]+)`", r"<font name='DejaVu' size='5.8'>\1</font>", text)
    return text


def render_pdf() -> None:
    pdfmetrics.registerFont(TTFont("DejaVu", "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf"))
    pdfmetrics.registerFontFamily("DejaVu", normal="DejaVu", bold="DejaVu", italic="DejaVu", boldItalic="DejaVu")

    styles = getSampleStyleSheet()
    base = ParagraphStyle("Base", parent=styles["BodyText"], fontName="DejaVu", fontSize=6.5, leading=8.5, spaceAfter=2.0, textColor=colors.HexColor("#172033"))
    h1 = ParagraphStyle("H1", parent=base, fontSize=10.2, leading=12.4, spaceBefore=1, spaceAfter=2.8, textColor=colors.HexColor("#0f172a"))
    h2 = ParagraphStyle("H2", parent=base, fontSize=8.2, leading=10.2, spaceBefore=3.6, spaceAfter=1.4, textColor=colors.HexColor("#123d68"))
    tc = ParagraphStyle("TC", parent=base, fontSize=4.6, leading=5.7, spaceAfter=0)

    page_w, page_h = A4
    margin = 8.5 * mm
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
                story.append(Spacer(1, 2.5))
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
                    ("LEFTPADDING", (0, 0), (-1, -1), 1.2),
                    ("RIGHTPADDING", (0, 0), (-1, -1), 1.2),
                    ("TOPPADDING", (0, 0), (-1, -1), 1.0),
                    ("BOTTOMPADDING", (0, 0), (-1, -1), 1.0),
                ]))
                story.append(tbl)
                story.append(Spacer(1, 2.2))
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
