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
    rows_a = {(r["m"], r["w"], r["s_budget"], r["arm"]): r for r in MEAS["rows"] if r["stream"] == "A"}
    arms = [
        ("coppersmith_split_advice", "coppersmith_split_advice", "#2563eb"),
        ("weight_restricted_bl_dp", "weight_restricted_bl_dp", "#dc2626"),
        ("randomized_perm_split_advice", "randomized_perm_split_advice", "#16a34a"),
        ("online_coppersmith_babystep_no_precomp", "online_no_precomp (P=0)", "#64748b"),
    ]
    regimes = [(32, 4), (32, 5), (32, 6), (40, 4), (40, 5), (40, 6)]

    svg_w, svg_h = 740, 310
    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{svg_w}" height="{svg_h}" viewBox="0 0 {svg_w} {svg_h}">',
        '<rect width="100%" height="100%" fill="#ffffff"/>',
        f'<text x="{svg_w / 2:.1f}" y="19" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="12" font-weight="bold" fill="#0f172a">LHW-PREPROCESSING-FRONTIER-20261223: S=4096 Normalized ST/|U| vs m=40 Online ops30</text>',
    ]

    # Panel A: log10(S * T / |U|) across all 6 (m, w) regimes at S = 4096 vs 0.50 falsifier floor
    pl_x0, pl_x1, p_y0, p_y1 = 52, 415, 42, 260
    pw = pl_x1 - pl_x0
    ph = p_y1 - p_y0
    ly_min, ly_max = -0.5, 2.0  # 10^-0.5 = 0.316 to 10^2.0 = 100

    def map_y_left(val: float) -> float:
        lv = max(ly_min, min(ly_max, math.log10(max(val, 1e-3))))
        return p_y0 + ph * (1.0 - (lv - ly_min) / (ly_max - ly_min))

    lines.append(f'<text x="{(pl_x0 + pl_x1) / 2:.1f}" y="35" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="9.8" font-weight="bold" fill="#1e293b">A. Normalized Frontier S*T / |U| at S=4096 (log scale)</text>')
    for gv, lbl, col, dash in [
        (0.5, "0.50 gate", "#dc2626", ' stroke-dasharray="4,3"'),
        (1.0, "1.0x |U|", "#0f172a", ' stroke-dasharray="3,2"'),
        (3.0, "3.0x", "#e2e8f0", ""),
        (10.0, "10x", "#e2e8f0", ""),
        (50.0, "50x", "#e2e8f0", ""),
    ]:
        yp = map_y_left(gv)
        sw = "1.3" if gv in (0.5, 1.0) else "0.8"
        lines.append(f'<line x1="{pl_x0}" y1="{yp:.1f}" x2="{pl_x1}" y2="{yp:.1f}" stroke="{col}" stroke-width="{sw}"{dash}/>')
        lines.append(f'<text x="{pl_x0 - 4}" y="{yp + 3:.1f}" text-anchor="end" font-family="DejaVu Sans, sans-serif" font-size="8" fill="#475569">{lbl}</text>')

    gw = pw / len(regimes)
    bw = 11.0
    for gi, (m, w) in enumerate(regimes):
        cx = pl_x0 + (gi + 0.5) * gw
        lines.append(f'<text x="{cx:.1f}" y="{p_y1 + 14}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="8.5" fill="#0f172a">({m},{w})</text>')
        for ai, (akey, _albl, color) in enumerate(arms):
            val = rows_a[(m, w, 4096, akey)]["st_over_u"]
            bx = cx + (ai - 1.5) * (bw + 2.0) - bw / 2.0
            yt = map_y_left(val)
            lines.append(f'<rect x="{bx:.1f}" y="{yt:.1f}" width="{bw:.1f}" height="{p_y1 - yt:.1f}" fill="{color}" opacity="0.88" rx="1.2"/>')

    # Panel B: Online ops30 across S in {64, 256, 1024, 4096} at (m=40, w=5) (log10 ops30)
    pr_x0, pr_x1 = 468, 725
    rw = pr_x1 - pr_x0
    ry_min, ry_max = 3.0, 5.4  # 10^3 to 2.5*10^5 ops30

    def map_y_right(val: float) -> float:
        lv = max(ry_min, min(ry_max, math.log10(max(val, 1.0))))
        return p_y0 + ph * (1.0 - (lv - ry_min) / (ry_max - ry_min))

    lines.append(f'<text x="{(pr_x0 + pr_x1) / 2:.1f}" y="35" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="9.8" font-weight="bold" fill="#1e293b">B. Online ops30 vs Storage S at (m=40, w=5)</text>')
    for gv, lbl in [(1e3, "1k"), (3e3, "3k"), (1e4, "10k"), (3e4, "30k"), (1e5, "100k")]:
        yp = map_y_right(gv)
        lines.append(f'<line x1="{pr_x0}" y1="{yp:.1f}" x2="{pr_x1}" y2="{yp:.1f}" stroke="#e2e8f0" stroke-width="0.8"/>')
        lines.append(f'<text x="{pr_x0 - 4}" y="{yp + 3:.1f}" text-anchor="end" font-family="DejaVu Sans, sans-serif" font-size="8" fill="#475569">{lbl}</text>')

    s_vals = [64, 256, 1024, 4096]
    xs = [pr_x0 + (i + 0.5) * (rw / len(s_vals)) for i in range(len(s_vals))]
    for x_pos, s_val in zip(xs, s_vals):
        lines.append(f'<text x="{x_pos:.1f}" y="{p_y1 + 14}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="8.5" fill="#0f172a">S={s_val}</text>')

    for akey, _albl, color in arms:
        pts = [(x_pos, map_y_right(rows_a[(40, 5, s_val, akey)]["online_ops30"])) for x_pos, s_val in zip(xs, s_vals)]
        poly = " ".join(f"{px:.1f},{py:.1f}" for px, py in pts)
        lines.append(f'<polyline fill="none" stroke="{color}" stroke-width="2.0" points="{poly}"/>')
        for px, py in pts:
            lines.append(f'<circle cx="{px:.1f}" cy="{py:.1f}" r="3.0" fill="{color}"/>')

    # Legend
    lx, ly = 36, 297
    for _ak, albl, color in arms:
        lines.append(f'<rect x="{lx}" y="{ly - 8}" width="10" height="8" fill="{color}" rx="1"/>')
        lines.append(f'<text x="{lx + 13}" y="{ly}" font-family="DejaVu Sans, sans-serif" font-size="8.2" fill="#334155">{html.escape(albl)}</text>')
        lx += 172

    lines.append("</svg>")
    SVG_OUT.write_text("\n".join(lines) + "\n", encoding="utf-8")


def inline_md(text: str) -> str:
    text = html.escape(text)
    text = re.sub(r"\*\*([^*]+)\*\*", r"<b>\1</b>", text)
    text = re.sub(r"`([^`]+)`", r"<font name='DejaVu' size='6.2'>\1</font>", text)
    return text


def render_pdf() -> None:
    pdfmetrics.registerFont(TTFont("DejaVu", "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf"))
    pdfmetrics.registerFontFamily("DejaVu", normal="DejaVu", bold="DejaVu", italic="DejaVu", boldItalic="DejaVu")

    styles = getSampleStyleSheet()
    base = ParagraphStyle("Base", parent=styles["BodyText"], fontName="DejaVu", fontSize=6.9, leading=9.1, spaceAfter=2.6, textColor=colors.HexColor("#172033"))
    h1 = ParagraphStyle("H1", parent=base, fontSize=11.0, leading=13.5, spaceBefore=1, spaceAfter=3.5, textColor=colors.HexColor("#0f172a"))
    h2 = ParagraphStyle("H2", parent=base, fontSize=8.8, leading=11.0, spaceBefore=4.5, spaceAfter=2.0, textColor=colors.HexColor("#123d68"))
    tc = ParagraphStyle("TC", parent=base, fontSize=5.1, leading=6.3, spaceAfter=0)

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
                story.append(Spacer(1, 3.5))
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
                    ("LEFTPADDING", (0, 0), (-1, -1), 1.6),
                    ("RIGHTPADDING", (0, 0), (-1, -1), 1.6),
                    ("TOPPADDING", (0, 0), (-1, -1), 1.3),
                    ("BOTTOMPADDING", (0, 0), (-1, -1), 1.3),
                ]))
                story.append(tbl)
                story.append(Spacer(1, 3.0))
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
