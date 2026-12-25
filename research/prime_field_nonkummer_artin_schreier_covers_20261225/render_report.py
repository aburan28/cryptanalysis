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
    svg_w, svg_h = 740, 305
    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{svg_w}" height="{svg_h}" viewBox="0 0 {svg_w} {svg_h}">',
        '<rect width="100%" height="100%" fill="#ffffff"/>',
        f'<text x="{svg_w / 2:.1f}" y="18" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="11.0" font-weight="bold" fill="#0f172a">NONKUMMER-ARTIN-SCHREIER-COVERS-20261225: Genus Floors &amp; Cold Transfer Cost</text>',
    ]

    p_y0, p_y1 = 42, 240
    ph = p_y1 - p_y0

    # Panel A: Panel 1 Cyclic ell-Cover Genera (L(2O) vs non-x-line L(3O)) + g=2 forbidden line
    ax0, ax1 = 36, 232
    aw = ax1 - ax0
    lines.append(f'<text x="{(ax0 + ax1) / 2:.1f}" y="34" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="8.8" font-weight="bold" fill="#1e293b">A. Panel 1: Cyclic ell-Cover Genus</text>')

    def map_y_g1(v: float) -> float:
        return p_y0 + ph * (1.0 - min(10.0, max(0.0, v)) / 10.0)

    for gv in [0, 2, 4, 6, 8, 10]:
        yp = map_y_g1(gv)
        col = "#dc2626" if gv == 2 else "#e2e8f0"
        dash = ' stroke-dasharray="3,2"' if gv == 2 else ""
        lines.append(f'<line x1="{ax0}" y1="{yp:.1f}" x2="{ax1}" y2="{yp:.1f}" stroke="{col}" stroke-width="0.9"{dash}/>')
        lines.append(f'<text x="{ax0 - 4}" y="{yp + 3:.1f}" text-anchor="end" font-family="DejaVu Sans, sans-serif" font-size="7.3" fill="#475569">{gv}</text>')

    a_bars = [
        ("l=3\nflex", 1, "#64748b"),
        ("l=3\ntan", 3, "#2563eb"),
        ("l=3\ngen", 4, "#2563eb"),
        ("l=5\n2tor", 5, "#0ea5e9"),
        ("l=5\ntan", 7, "#0ea5e9"),
        ("l=5\ngen", 9, "#0ea5e9"),
    ]
    agw = aw / len(a_bars)
    abw = 18.0
    for idx, (lbl, val, col) in enumerate(a_bars):
        cx = ax0 + (idx + 0.5) * agw
        yt = map_y_g1(val)
        lines.append(f'<rect x="{cx - abw / 2:.1f}" y="{yt:.1f}" width="{abw:.1f}" height="{p_y1 - yt:.1f}" fill="{col}" opacity="0.90" rx="1.2"/>')
        lines.append(f'<text x="{cx:.1f}" y="{yt - 3:.1f}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="7.2" fill="#0f172a">g={val}</text>')
        p1_l, p2_l = lbl.split("\n")
        lines.append(f'<text x="{cx:.1f}" y="{p_y1 + 10}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="6.8" fill="#334155">{p1_l}</text>')
        lines.append(f'<text x="{cx:.1f}" y="{p_y1 + 18}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="6.8" fill="#334155">{p2_l}</text>')

    # Panel B: Panel 2 Wild Artin-Schreier & Weil-Descent Genus Growth (p=3,5,7 & m_AS=1..3)
    bx0, bx1 = 272, 496
    bw_tot = bx1 - bx0
    lines.append(f'<text x="{(bx0 + bx1) / 2:.1f}" y="34" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="8.8" font-weight="bold" fill="#1e293b">B. Panel 2: Wild AS &amp; Weil Genus</text>')

    def map_y_g2(v: float) -> float:
        return p_y0 + ph * (1.0 - min(42.0, max(0.0, v)) / 42.0)

    for gv in [0, 10, 20, 30, 40]:
        yp = map_y_g2(gv)
        lines.append(f'<line x1="{bx0}" y1="{yp:.1f}" x2="{bx1}" y2="{yp:.1f}" stroke="#e2e8f0" stroke-width="0.9"/>')
        lines.append(f'<text x="{bx0 - 4}" y="{yp + 3:.1f}" text-anchor="end" font-family="DejaVu Sans, sans-serif" font-size="7.3" fill="#475569">{gv}</text>')

    b_bars = [
        ("p3\ny-r", 3, "#16a34a"),
        ("p3\nx", 4, "#2563eb"),
        ("p5\nx", 7, "#2563eb"),
        ("p7\nx", 10, "#2563eb"),
        ("p7\nL3O", 13, "#7c3aed"),
        ("W3\nm2", 13, "#dc2626"),
        ("W5\nm2", 37, "#dc2626"),
        ("W3\nm3", 40, "#dc2626"),
    ]
    bgw = bw_tot / len(b_bars)
    bbw = 17.0
    for idx, (lbl, val, col) in enumerate(b_bars):
        cx = bx0 + (idx + 0.5) * bgw
        yt = map_y_g2(val)
        lines.append(f'<rect x="{cx - bbw / 2:.1f}" y="{yt:.1f}" width="{bbw:.1f}" height="{p_y1 - yt:.1f}" fill="{col}" opacity="0.90" rx="1.2"/>')
        lines.append(f'<text x="{cx:.1f}" y="{yt - 3:.1f}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="7.0" fill="#0f172a">{val}</text>')
        p1_l, p2_l = lbl.split("\n")
        lines.append(f'<text x="{cx:.1f}" y="{p_y1 + 10}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="6.8" fill="#334155">{p1_l}</text>')
        lines.append(f'<text x="{cx:.1f}" y="{p_y1 + 18}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="6.8" fill="#334155">{p2_l}</text>')

    # Panel C: Panel 3 Cold F_p (12b..18b) L(3O) Cover IC vs W=16 Rho ops30 (log10)
    cx0, cx1 = 538, 728
    cw = cx1 - cx0
    lines.append(f'<text x="{(cx0 + cx1) / 2:.1f}" y="34" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="8.8" font-weight="bold" fill="#1e293b">C. Panel 3: F_p ops30 (log)</text>')

    ry_min, ry_max = 4.0, 6.2
    def map_y_ops(val: float) -> float:
        lv = max(ry_min, min(ry_max, math.log10(max(val, 1.0))))
        return p_y0 + ph * (1.0 - (lv - ry_min) / (ry_max - ry_min))

    for gv, lbl in [(1e4, "10k"), (1e5, "100k"), (1e6, "1M")]:
        yp = map_y_ops(gv)
        lines.append(f'<line x1="{cx0}" y1="{yp:.1f}" x2="{cx1}" y2="{yp:.1f}" stroke="#e2e8f0" stroke-width="0.9"/>')
        lines.append(f'<text x="{cx0 - 4}" y="{yp + 3:.1f}" text-anchor="end" font-family="DejaVu Sans, sans-serif" font-size="7.3" fill="#475569">{lbl}</text>')

    fp_rows = MEAS["panel3_fp_rows"]
    cgw = cw / len(fp_rows)
    cbw = 14.0
    for idx, r in enumerate(fp_rows):
        cx = cx0 + (idx + 0.5) * cgw
        y_rho = map_y_ops(r["mean_rho_ops30"])
        y_ic = map_y_ops(r["mean_cover_ic_ops30"])
        lines.append(f'<rect x="{cx - cbw - 1:.1f}" y="{y_rho:.1f}" width="{cbw:.1f}" height="{p_y1 - y_rho:.1f}" fill="#2563eb" opacity="0.90" rx="1.2"/>')
        lines.append(f'<rect x="{cx + 1:.1f}" y="{y_ic:.1f}" width="{cbw:.1f}" height="{p_y1 - y_ic:.1f}" fill="#dc2626" opacity="0.90" rx="1.2"/>')
        lines.append(f'<text x="{cx:.1f}" y="{p_y1 + 10}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="7.4" fill="#0f172a">{r["bits"]}b</text>')
        lines.append(f'<text x="{cx:.1f}" y="{y_ic - 3:.1f}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="6.9" fill="#991b1b">{r["cover_vs_rho_ops30_ratio"]:.2f}x</text>')

    # Legends & footer
    leg = [
        ("g=2 forbidden", "#dc2626"),
        ("ell=3 / x-line AS", "#2563eb"),
        ("ell=5", "#0ea5e9"),
        ("char-3 y-red", "#16a34a"),
        ("L(3O) p>=5", "#7c3aed"),
        ("Weil AS / Cover IC", "#dc2626"),
    ]
    lx = 24
    for lbl, col in leg:
        lines.append(f'<rect x="{lx}" y="272" width="8" height="7" fill="{col}" rx="1"/>')
        lines.append(f'<text x="{lx + 11}" y="279" font-family="DejaVu Sans, sans-serif" font-size="7.2" fill="#334155">{html.escape(lbl)}</text>')
        lx += 118

    lines.append('<text x="370" y="296" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="7.2" fill="#475569">All numbers [pcc:unverified]. Panel 1: 60/60 exact (0 genus-2); Panel 2: 48/48 exact; Panel 3: 1,920/1,920 pushforwards &amp; 480/480 exact solves; Lean 4: 36 theorems.</text>')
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
    base = ParagraphStyle("Base", parent=styles["BodyText"], fontName="DejaVu", fontSize=6.6, leading=8.5, spaceAfter=2.1, textColor=colors.HexColor("#172033"))
    h1 = ParagraphStyle("H1", parent=base, fontSize=10.3, leading=12.6, spaceBefore=1, spaceAfter=2.8, textColor=colors.HexColor("#0f172a"))
    h2 = ParagraphStyle("H2", parent=base, fontSize=8.3, leading=10.2, spaceBefore=3.8, spaceAfter=1.5, textColor=colors.HexColor("#123d68"))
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
                    ("LEFTPADDING", (0, 0), (-1, -1), 1.3),
                    ("RIGHTPADDING", (0, 0), (-1, -1), 1.3),
                    ("TOPPADDING", (0, 0), (-1, -1), 1.0),
                    ("BOTTOMPADDING", (0, 0), (-1, -1), 1.0),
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
