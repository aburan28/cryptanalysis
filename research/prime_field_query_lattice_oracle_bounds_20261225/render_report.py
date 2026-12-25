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
    p1b_20 = [r for r in MEAS["panel1b_rows"] if r["bits"] == 20]
    p2_rho = {r["bits"]: r for r in MEAS["panel2_rho_rows"]}
    p2_blind = {}
    for r in MEAS["panel2_blind_rows"]:
        key = (r["bits"], r["m_arity"])
        val = r["sa13c_charged_work"]
        if key not in p2_blind or val < p2_blind[key]:
            p2_blind[key] = val

    svg_w, svg_h = 740, 310
    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{svg_w}" height="{svg_h}" viewBox="0 0 {svg_w} {svg_h}">',
        '<rect width="100%" height="100%" fill="#ffffff"/>',
        f'<text x="{svg_w / 2:.1f}" y="18" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="11.0" font-weight="bold" fill="#0f172a">QUERY-LATTICE-ORACLE-BOUNDS-20261225: Degree-D DL Penalty vs SA-13c &amp; m&gt;=3 Lattice Barrier</text>',
    ]

    # Panel A: Degree-D Query Count Q(D) vs DL-Charged Work W_DL(D) = Q*D at 20b (log-log)
    pl_x0, pl_x1, p_y0, p_y1 = 50, 355, 42, 254
    pw = pl_x1 - pl_x0
    ph = p_y1 - p_y0

    def map_x_left(deg: int) -> float:
        lx = math.log2(deg)
        return pl_x0 + pw * (lx / 5.2)

    ly_min_a, ly_max_a = 1.9, 3.9

    def map_y_left(val: float) -> float:
        lv = max(ly_min_a, min(ly_max_a, math.log10(max(val, 1.0))))
        return p_y0 + ph * (1.0 - (lv - ly_min_a) / (ly_max_a - ly_min_a))

    lines.append(f'<text x="{(pl_x0 + pl_x1) / 2:.1f}" y="35" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="9.2" font-weight="bold" fill="#1e293b">A. 20b Degree-D Game: Q(D) vs W_DL = Q*D</text>')
    for gv, lbl in [(100, "100"), (300, "300"), (1000, "1k"), (3000, "3k")]:
        yp = map_y_left(gv)
        lines.append(f'<line x1="{pl_x0}" y1="{yp:.1f}" x2="{pl_x1}" y2="{yp:.1f}" stroke="#e2e8f0" stroke-width="0.9"/>')
        lines.append(f'<text x="{pl_x0 - 4}" y="{yp + 3:.1f}" text-anchor="end" font-family="DejaVu Sans, sans-serif" font-size="8" fill="#475569">{lbl}</text>')

    for deg in [1, 2, 4, 8, 16, 32]:
        xp = map_x_left(deg)
        lines.append(f'<text x="{xp:.1f}" y="{p_y1 + 13}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="8" fill="#0f172a">D={deg}</text>')

    # sqrt(N) reference line
    sqrt_n_20 = math.sqrt(p1b_20[0]["mean_n"])
    yp_sq = map_y_left(sqrt_n_20)
    lines.append(f'<line x1="{pl_x0}" y1="{yp_sq:.1f}" x2="{pl_x1}" y2="{yp_sq:.1f}" stroke="#64748b" stroke-width="1.1" stroke-dasharray="4,3"/>')

    pts_q = [(r["degree_d"], r["mean_collision_queries"]) for r in p1b_20]
    pts_w = [(r["degree_d"], r["mean_dl_charged_work"]) for r in p1b_20]
    for col, pts in [("#2563eb", pts_q), ("#dc2626", pts_w)]:
        poly = " ".join(f"{map_x_left(d):.1f},{map_y_left(v):.1f}" for d, v in pts)
        lines.append(f'<polyline fill="none" stroke="{col}" stroke-width="2.0" points="{poly}"/>')
        for d, v in pts:
            lines.append(f'<circle cx="{map_x_left(d):.1f}" cy="{map_y_left(v):.1f}" r="2.8" fill="{col}"/>')

    # Panel B: Panel 2 log10(Work) vs bits (14b..22b) for SA-13c m=2, m=3, m=4 vs matched W=16 rho
    pr_x0, pr_x1 = 418, 725
    rw = pr_x1 - pr_x0
    bits_list = [14, 16, 18, 20, 22]
    ly_min_b, ly_max_b = 2.0, 8.0

    def map_x_right(b: int) -> float:
        return pr_x0 + rw * ((b - 13.5) / (22.5 - 13.5))

    def map_y_right(val: float) -> float:
        lv = max(ly_min_b, min(ly_max_b, math.log10(max(val, 1.0))))
        return p_y0 + ph * (1.0 - (lv - ly_min_b) / (ly_max_b - ly_min_b))

    lines.append(f'<text x="{(pr_x0 + pr_x1) / 2:.1f}" y="35" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="9.2" font-weight="bold" fill="#1e293b">B. SA-13c Lattice-Query Work vs Matched Rho</text>')
    for gv, lbl in [(1e2, "1e2"), (1e4, "1e4"), (1e6, "1e6"), (1e8, "1e8")]:
        yp = map_y_right(gv)
        lines.append(f'<line x1="{pr_x0}" y1="{yp:.1f}" x2="{pr_x1}" y2="{yp:.1f}" stroke="#e2e8f0" stroke-width="0.9"/>')
        lines.append(f'<text x="{pr_x0 - 4}" y="{yp + 3:.1f}" text-anchor="end" font-family="DejaVu Sans, sans-serif" font-size="8" fill="#475569">{lbl}</text>')

    for b in bits_list:
        xp = map_x_right(b)
        lines.append(f'<text x="{xp:.1f}" y="{p_y1 + 13}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="8" fill="#0f172a">{b}b</text>')

    series_b = [
        (f"m=2 L2 SA-13c ({MEAS['panel2_m2_sa13c_slope']:.2f})", "#dc2626", [(b, p2_blind[(b, 2)]) for b in bits_list]),
        (f"m=4 charged ({MEAS['panel2_m4_charged_slope']:.2f})", "#f97316", [(b, p2_blind[(b, 4)]) for b in bits_list]),
        (f"m=3 charged ({MEAS['panel2_m3_charged_slope']:.2f})", "#d97706", [(b, p2_blind[(b, 3)]) for b in bits_list]),
        (f"W=16 Pollard rho ({MEAS['panel2_rho_slope']:.2f})", "#16a34a", [(b, p2_rho[b]["mean_group_ops"]) for b in bits_list]),
    ]
    for _lbl, col, pts in series_b:
        poly = " ".join(f"{map_x_right(b):.1f},{map_y_right(v):.1f}" for b, v in pts)
        lines.append(f'<polyline fill="none" stroke="{col}" stroke-width="2.0" points="{poly}"/>')
        for b, v in pts:
            lines.append(f'<circle cx="{map_x_right(b):.1f}" cy="{map_y_right(v):.1f}" r="2.8" fill="{col}"/>')

    # Compact legends
    leg_a = [
        ("W_DL = Q*D (slope +0.50)", "#dc2626"),
        ("Raw Q(D) (slope -0.50)", "#2563eb"),
        ("sqrt(N) floor", "#64748b"),
    ]
    lx = 24
    for lbl, col in leg_a:
        lines.append(f'<rect x="{lx}" y="278" width="9" height="7" fill="{col}" rx="1"/>')
        lines.append(f'<text x="{lx + 12}" y="285" font-family="DejaVu Sans, sans-serif" font-size="7.4" fill="#334155">{html.escape(lbl)}</text>')
        lx += 116

    lx = 392
    for lbl, col, _ in series_b[:2]:
        lines.append(f'<rect x="{lx}" y="278" width="9" height="7" fill="{col}" rx="1"/>')
        lines.append(f'<text x="{lx + 12}" y="285" font-family="DejaVu Sans, sans-serif" font-size="7.4" fill="#334155">{html.escape(lbl)}</text>')
        lx += 155
    lx = 392
    for lbl, col, _ in series_b[2:]:
        lines.append(f'<rect x="{lx}" y="294" width="9" height="7" fill="{col}" rx="1"/>')
        lines.append(f'<text x="{lx + 12}" y="301" font-family="DejaVu Sans, sans-serif" font-size="7.4" fill="#334155">{html.escape(lbl)}</text>')
        lx += 155

    lines.append("</svg>")
    SVG_OUT.write_text("\n".join(lines) + "\n", encoding="utf-8")


def inline_md(text: str) -> str:
    text = html.escape(text)
    text = re.sub(r"\*\*([^*]+)\*\*", r"<b>\1</b>", text)
    text = re.sub(r"`([^`]+)`", r"<font name='DejaVu' size='5.9'>\1</font>", text)
    return text


def render_pdf() -> None:
    pdfmetrics.registerFont(TTFont("DejaVu", "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf"))
    pdfmetrics.registerFontFamily("DejaVu", normal="DejaVu", bold="DejaVu", italic="DejaVu", boldItalic="DejaVu")

    styles = getSampleStyleSheet()
    base = ParagraphStyle("Base", parent=styles["BodyText"], fontName="DejaVu", fontSize=6.7, leading=8.8, spaceAfter=2.2, textColor=colors.HexColor("#172033"))
    h1 = ParagraphStyle("H1", parent=base, fontSize=10.6, leading=13.0, spaceBefore=1, spaceAfter=3.0, textColor=colors.HexColor("#0f172a"))
    h2 = ParagraphStyle("H2", parent=base, fontSize=8.5, leading=10.6, spaceBefore=4.0, spaceAfter=1.6, textColor=colors.HexColor("#123d68"))
    h3 = ParagraphStyle("H3", parent=base, fontSize=7.4, leading=9.4, spaceBefore=2.4, spaceAfter=1.2, textColor=colors.HexColor("#334155"))
    tc = ParagraphStyle("TC", parent=base, fontSize=4.8, leading=5.9, spaceAfter=0)

    page_w, page_h = A4
    margin = 9 * mm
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
                story.append(Spacer(1, 2.8))
                inserted_svg = True
            story.append(Paragraph(inline_md(line[3:]), h2))
            i += 1
            continue
        if line.startswith("### "):
            story.append(Paragraph(inline_md(line[4:]), h3))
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
                    ("LEFTPADDING", (0, 0), (-1, -1), 1.3),
                    ("RIGHTPADDING", (0, 0), (-1, -1), 1.3),
                    ("TOPPADDING", (0, 0), (-1, -1), 1.1),
                    ("BOTTOMPADDING", (0, 0), (-1, -1), 1.1),
                ]))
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
