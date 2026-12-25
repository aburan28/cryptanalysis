#!/usr/bin/env python3
"""Render REPORT.svg and REPORT.pdf (< 64 KiB each) from results/measurements.json and REPORT.md.

Document-generation glue only: performs zero curve arithmetic or claim validation.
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
    svg_w, svg_h = 740, 315
    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{svg_w}" height="{svg_h}" viewBox="0 0 {svg_w} {svg_h}">',
        '<rect width="100%" height="100%" fill="#ffffff"/>',
        f'<text x="{svg_w / 2:.1f}" y="19" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="10.8" font-weight="bold" fill="#0f172a">NF-XEDNI-GROWING-RANK-20261225: Prop 3 Height Slopes, r=6..12 Discriminant/Cost &amp; 256b Overdetermination</text>',
    ]

    p_y0, p_y1 = 44, 248
    ph = p_y1 - p_y0

    # Panel A: Panel 1 Absolute vs Relative Weil Height Slopes (h_abs vs h_K across 8 strata)
    ax0, ax1 = 40, 248
    aw = ax1 - ax0
    lines.append(
        f'<text x="{(ax0 + ax1) / 2:.1f}" y="36" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="8.8" font-weight="bold" fill="#1e293b">A. Panel 1: h_abs vs h_K Slopes</text>'
    )

    def map_y_slope(v: float) -> float:
        cl = max(0.0, min(2.3, v))
        return p_y0 + ph * (1.0 - cl / 2.3)

    for gv in [0.0, 0.5, 1.0, 1.5, 2.0]:
        yp = map_y_slope(gv)
        col = "#94a3b8" if abs(gv - 1.0) < 1e-6 or abs(gv - 2.0) < 1e-6 else "#e2e8f0"
        dash = ' stroke-dasharray="3,2"' if abs(gv - 1.0) < 1e-6 or abs(gv - 2.0) < 1e-6 else ""
        lines.append(f'<line x1="{ax0}" y1="{yp:.1f}" x2="{ax1}" y2="{yp:.1f}" stroke="{col}" stroke-width="0.9"{dash}/>')
        lines.append(f'<text x="{ax0 - 4}" y="{yp + 3:.1f}" text-anchor="end" font-family="DejaVu Sans, sans-serif" font-size="7.4" fill="#475569">{gv:.1f}</text>')

    strata = MEAS["panel1_strata"]
    short_lbls = ["i,1", "i,2", "w3,1", "w3,2", "s2,1", "s2,2", "c2,1", "c2,2"]
    gw = aw / len(strata)
    bw = 8.5
    for idx, (st, lbl) in enumerate(zip(strata, short_lbls)):
        cx = ax0 + (idx + 0.5) * gw
        lines.append(f'<text x="{cx:.1f}" y="{p_y1 + 11}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="6.8" fill="#0f172a">{lbl}</text>')
        for bi, (val, col) in enumerate([(st["measured_abs_slope"], "#0ea5e9"), (st["measured_rel_slope"], "#dc2626")]):
            bx = cx + (bi - 0.5) * (bw + 1.5) - bw / 2.0
            yt = map_y_slope(val)
            lines.append(f'<rect x="{bx:.1f}" y="{yt:.1f}" width="{bw:.1f}" height="{p_y1 - yt:.1f}" fill="{col}" opacity="0.90" rx="1.0"/>')

    # Panel B: Panel 2 Xedni/Rho E2E Cost Ratio at b=14 across r=6..12 (fresh vs reused)
    bx0, bx1 = 294, 514
    bw_tot = bx1 - bx0
    lines.append(
        f'<text x="{(bx0 + bx1) / 2:.1f}" y="36" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="8.8" font-weight="bold" fill="#1e293b">B. Panel 2: E2E Xedni / Rho (14b)</text>'
    )

    def map_y_ratio(v: float) -> float:
        cl = max(0.0, min(10.0, v))
        return p_y0 + ph * (1.0 - cl / 10.0)

    for gv in [0.0, 1.0, 2.5, 5.0, 7.5, 10.0]:
        yp = map_y_ratio(gv)
        col = "#dc2626" if abs(gv - 1.0) < 1e-6 else "#e2e8f0"
        dash = ' stroke-dasharray="3,2"' if abs(gv - 1.0) < 1e-6 else ""
        lines.append(f'<line x1="{bx0}" y1="{yp:.1f}" x2="{bx1}" y2="{yp:.1f}" stroke="{col}" stroke-width="0.9"{dash}/>')
        lines.append(f'<text x="{bx0 - 4}" y="{yp + 3:.1f}" text-anchor="end" font-family="DejaVu Sans, sans-serif" font-size="7.4" fill="#475569">{gv:.1f}x</text>')

    p2_b14 = {(c["r"], c["mask_mode"]): c for c in MEAS["panel2_cells"] if c["bits"] == 14}
    ranks = [6, 7, 8, 9, 10, 12]
    rgw = bw_tot / len(ranks)
    rbw = 11.0
    for ri, r in enumerate(ranks):
        cx = bx0 + (ri + 0.5) * rgw
        lines.append(f'<text x="{cx:.1f}" y="{p_y1 + 11}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="7.6" fill="#0f172a">r={r}</text>')
        for mi, (mk, col) in enumerate([("fresh_mask", "#2563eb"), ("reused_mask", "#f59e0b")]):
            val = p2_b14[(r, mk)]["xedni_over_rho_ops30"]
            bx = cx + (mi - 0.5) * (rbw + 2.0) - rbw / 2.0
            yt = map_y_ratio(val)
            lines.append(f'<rect x="{bx:.1f}" y="{yt:.1f}" width="{rbw:.1f}" height="{p_y1 - yt:.1f}" fill="{col}" opacity="0.90" rx="1.1"/>')

    # Panel C: Panel 3 256-Bit Silverman-Suzuki log2(R_min) vs Cubic Overdetermination (r=2..32)
    cx0, cx1 = 558, 728
    cw = cx1 - cx0
    lines.append(
        f'<text x="{(cx0 + cx1) / 2:.1f}" y="36" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="8.8" font-weight="bold" fill="#1e293b">C. Panel 3: 256b Packing vs Fit Gap</text>'
    )

    def map_x_r(r: int) -> float:
        return cx0 + cw * (r - 2) / 30.0

    def map_y_l2r(v: float) -> float:
        cl = max(0.0, min(130.0, v))
        return p_y0 + ph * (1.0 - cl / 130.0)

    for gv in [0, 32, 64, 96, 128]:
        yp = map_y_l2r(gv)
        lines.append(f'<line x1="{cx0}" y1="{yp:.1f}" x2="{cx1}" y2="{yp:.1f}" stroke="#e2e8f0" stroke-width="0.9"/>')
        lines.append(f'<text x="{cx0 - 4}" y="{yp + 3:.1f}" text-anchor="end" font-family="DejaVu Sans, sans-serif" font-size="7.2" fill="#475569">{gv}</text>')

    # Shade cubic overdetermination zone r >= 10
    x10 = map_x_r(10)
    lines.append(f'<rect x="{x10:.1f}" y="{p_y0}" width="{cx1 - x10:.1f}" height="{ph}" fill="#fee2e2" opacity="0.45"/>')
    lines.append(f'<line x1="{x10:.1f}" y1="{p_y0}" x2="{x10:.1f}" y2="{p_y1}" stroke="#dc2626" stroke-width="1.0" stroke-dasharray="3,2"/>')
    lines.append(f'<text x="{(x10 + cx1) / 2:.1f}" y="{p_y0 + 13}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="7.0" fill="#991b1b">Cubic Overdet (r&gt;=10)</text>')

    pts_poly = []
    for row in MEAS["panel3_rows"]:
        xr = map_x_r(row["r"])
        yr = map_y_l2r(row["ss_log2_r_min"])
        pts_poly.append(f"{xr:.1f},{yr:.1f}")
    lines.append(f'<polyline fill="none" stroke="#16a34a" stroke-width="2.0" points="{" ".join(pts_poly)}"/>')

    # Overdetermination bar curve (scaled x4 to share y-axis visually)
    od_poly = []
    for row in MEAS["panel3_rows"]:
        xr = map_x_r(row["r"])
        yr = map_y_l2r(row["plane_cubic_overdet"] * 4.0)
        od_poly.append(f"{xr:.1f},{yr:.1f}")
    lines.append(f'<polyline fill="none" stroke="#dc2626" stroke-width="1.6" stroke-dasharray="4,2" points="{" ".join(od_poly)}"/>')

    for rx in [2, 9, 16, 24, 32]:
        xp = map_x_r(rx)
        lines.append(f'<text x="{xp:.1f}" y="{p_y1 + 11}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="7.2" fill="#0f172a">{rx}</text>')

    # Legends
    leg_items = [
        (36, "h_abs (f/d)", "#0ea5e9"),
        (114, "h_K (f)", "#dc2626"),
        (288, "Fresh Mask", "#2563eb"),
        (376, "Reused Mask (M=20)", "#f59e0b"),
        (542, "log2(X/lam)", "#16a34a"),
        (630, "4*(s-9) Overdet", "#dc2626"),
    ]
    for lx, lbl, col in leg_items:
        lines.append(f'<rect x="{lx}" y="274" width="8" height="7" fill="{col}" rx="1"/>')
        lines.append(f'<text x="{lx + 11}" y="281" font-family="DejaVu Sans, sans-serif" font-size="7.3" fill="#334155">{html.escape(lbl)}</text>')

    lines.append(
        '<text x="370" y="303" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="7.3" fill="#475569">All numbers [pcc:unverified]. Panel 1: 3,200 LLL lifts (80/80 planted); Panel 2: 768 trials (30/30 planted, 0/256 blind r>=10 fits); Panel 3: 256b T=16.</text>'
    )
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
    base = ParagraphStyle(
        "Base",
        parent=styles["BodyText"],
        fontName="DejaVu",
        fontSize=6.5,
        leading=8.5,
        spaceAfter=2.1,
        textColor=colors.HexColor("#172033"),
    )
    h1 = ParagraphStyle("H1", parent=base, fontSize=10.2, leading=12.4, spaceBefore=1, spaceAfter=2.8, textColor=colors.HexColor("#0f172a"))
    h2 = ParagraphStyle("H2", parent=base, fontSize=8.2, leading=10.2, spaceBefore=3.8, spaceAfter=1.5, textColor=colors.HexColor("#123d68"))
    tc = ParagraphStyle("TC", parent=base, fontSize=4.6, leading=5.6, spaceAfter=0)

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
                tbl.setStyle(
                    TableStyle(
                        [
                            ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#e2e8f0")),
                            ("GRID", (0, 0), (-1, -1), 0.3, colors.HexColor("#cbd5e1")),
                            ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
                            ("LEFTPADDING", (0, 0), (-1, -1), 1.2),
                            ("RIGHTPADDING", (0, 0), (-1, -1), 1.2),
                            ("TOPPADDING", (0, 0), (-1, -1), 1.0),
                            ("BOTTOMPADDING", (0, 0), (-1, -1), 1.0),
                        ]
                    )
                )
                story.append(tbl)
                story.append(Spacer(1, 2.4))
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
