#!/usr/bin/env python3
"""Generate REPORT.svg and render REPORT.md + REPORT.svg into REPORT.pdf (< 64 KiB)."""
from __future__ import annotations

import html
import json
import math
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
MEAS_PATH = ROOT / "results" / "measurements.json"
SVG_PATH = ROOT / "REPORT.svg"
PDF_PATH = ROOT / "REPORT.pdf"


def generate_svg(meas: dict) -> None:
    ladders = meas["d_solv_ladders_d2_to_8"]
    slopes = meas["ols_slopes_d3_to_8"]
    runs = meas["runs"]

    # Extract peak F4 cols and Macaulay widths at m=4, d=2..8
    ds = list(range(2, 9))
    m4_unsym_cols = []
    m4_sym_cols = []
    m4_mitm = []
    m4_dmac_width = []
    for d in ds:
        u_rows = [r for r in runs if r["panel"] == 1 and r["m"] == 4 and r["d"] == d and r["arm"] == "unsym_semaev"]
        s_rows = [r for r in runs if r["panel"] == 1 and r["m"] == 4 and r["d"] == d and r["arm"] == "sym_semaev"]
        m4_unsym_cols.append(max(r["max_f4_cols"] for r in u_rows))
        m4_sym_cols.append(max(r["max_f4_cols"] for r in s_rows))
        m4_mitm.append(d ** 2)
        dmac_sym = 8 + 4 * d - 8 + 1
        m4_dmac_width.append(math.comb(4 + dmac_sym, 4))

    w, h = 860, 340
    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">',
        '<rect width="100%" height="100%" fill="#f8fafc"/>',
        '<text x="430" y="22" font-family="DejaVu Sans, sans-serif" font-size="12.5" font-weight="bold" fill="#0f172a" text-anchor="middle">'
        'SEMAEV-SOLVING-DEGREE-LB-20261222: Linear Solving-Degree Growth vs BFS d_SR &amp; Macaulay Width vs MITM</text>',
    ]

    # Left panel: d_solv vs d (x: 55..410, y: 48..285)
    lx0, lx1, ly0, ly1 = 55, 410, 48, 285
    lines.append(f'<rect x="{lx0}" y="{ly0}" width="{lx1-lx0}" height="{ly1-ly0}" fill="#ffffff" stroke="#cbd5e1" stroke-width="1"/>')
    lines.append(f'<text x="{(lx0+lx1)/2}" y="40" font-family="DejaVu Sans, sans-serif" font-size="10" font-weight="bold" fill="#1e3a8a" text-anchor="middle">A. F4 Solving Degree d_solv(m, d) Across d = |B| in 2..8</text>')

    def map_lx(d_val: float) -> float:
        return lx0 + (d_val - 2.0) / 6.0 * (lx1 - lx0)

    def map_ly(deg_val: float) -> float:
        return ly1 - (deg_val / 30.0) * (ly1 - ly0)

    for yv in [0, 5, 10, 15, 20, 25, 30]:
        yp = map_ly(yv)
        lines.append(f'<line x1="{lx0}" y1="{yp:.1f}" x2="{lx1}" y2="{yp:.1f}" stroke="#e2e8f0" stroke-width="0.7"/>')
        lines.append(f'<text x="{lx0-6}" y="{yp+3:.1f}" font-family="DejaVu Sans, sans-serif" font-size="8" fill="#475569" text-anchor="end">{yv}</text>')
    for dv in ds:
        xp = map_lx(dv)
        lines.append(f'<line x1="{xp:.1f}" y1="{ly0}" x2="{xp:.1f}" y2="{ly1}" stroke="#f1f5f9" stroke-width="0.7"/>')
        lines.append(f'<text x="{xp:.1f}" y="{ly1+13}" font-family="DejaVu Sans, sans-serif" font-size="8" fill="#475569" text-anchor="middle">{dv}</text>')
    lines.append(f'<text x="{(lx0+lx1)/2}" y="{ly1+26}" font-family="DejaVu Sans, sans-serif" font-size="8.5" fill="#1e293b" text-anchor="middle">Factor-Base Degree d = |B|</text>')

    series_left = [
        ("m4_unsym_semaev", "#b91c1c", "3,0", f"m=4 unsym (slope {slopes['m4_unsym_semaev']:.2f})"),
        ("m4_sym_semaev", "#2563eb", "3,0", f"m=4 sym == SR ctrl (slope {slopes['m4_sym_semaev']:.2f})"),
        ("m3_unsym_semaev", "#ea580c", "4,2", f"m=3 unsym (slope {slopes['m3_unsym_semaev']:.2f})"),
        ("m3_sym_semaev", "#0891b2", "3,0", f"m=3 sym == SR ctrl (slope {slopes['m3_sym_semaev']:.2f})"),
        ("m4_planted_syzygy_ctrl", "#16a34a", "2,2", "m=4 planted RR syzygy (d_FF=3)"),
        ("m2_sym_semaev", "#64748b", "3,0", f"m=2 sym == SR ctrl (slope {slopes['m2_sym_semaev']:.2f})"),
    ]
    for idx, (key, col, dash, label) in enumerate(series_left):
        vals = ladders[key]
        pts = " ".join(f"{map_lx(d):.1f},{map_ly(v):.1f}" for d, v in zip(ds, vals))
        dash_attr = "" if dash == "3,0" else f' stroke-dasharray="{dash}"'
        lines.append(f'<polyline fill="none" stroke="{col}" stroke-width="1.8"{dash_attr} points="{pts}"/>')
        for d, v in zip(ds, vals):
            lines.append(f'<circle cx="{map_lx(d):.1f}" cy="{map_ly(v):.1f}" r="2.5" fill="{col}"/>')
        ly_leg = ly0 + 11 + idx * 12
        lines.append(f'<line x1="{lx0+8}" y1="{ly_leg-3}" x2="{lx0+24}" y2="{ly_leg-3}" stroke="{col}" stroke-width="1.8"{dash_attr}/>')
        lines.append(f'<text x="{lx0+28}" y="{ly_leg}" font-family="DejaVu Sans, sans-serif" font-size="7.4" fill="#0f172a">{html.escape(label)}</text>')

    # Right panel: log10 width at m=4 vs MITM d^2 (x: 475..830, y: 48..285)
    rx0, rx1, ry0, ry1 = 475, 830, 48, 285
    lines.append(f'<rect x="{rx0}" y="{ry0}" width="{rx1-rx0}" height="{ry1-ry0}" fill="#ffffff" stroke="#cbd5e1" stroke-width="1"/>')
    lines.append(f'<text x="{(rx0+rx1)/2}" y="40" font-family="DejaVu Sans, sans-serif" font-size="10" font-weight="bold" fill="#1e3a8a" text-anchor="middle">B. m = 4 Macaulay Matrix Width vs Flat MITM d^2 (log10)</text>')

    def map_rx(d_val: float) -> float:
        return rx0 + (d_val - 2.0) / 6.0 * (rx1 - rx0)

    def map_ry(val: float) -> float:
        lv = math.log10(max(val, 1.0))
        return ry1 - (lv / 5.5) * (ry1 - ry0)

    for exp_v in range(0, 6):
        yp = map_ry(10 ** exp_v)
        lines.append(f'<line x1="{rx0}" y1="{yp:.1f}" x2="{rx1}" y2="{yp:.1f}" stroke="#e2e8f0" stroke-width="0.7"/>')
        lines.append(f'<text x="{rx0-6}" y="{yp+3:.1f}" font-family="DejaVu Sans, sans-serif" font-size="8" fill="#475569" text-anchor="end">10^{exp_v}</text>')
    for dv in ds:
        xp = map_rx(dv)
        lines.append(f'<line x1="{xp:.1f}" y1="{ry0}" x2="{xp:.1f}" y2="{ry1}" stroke="#f1f5f9" stroke-width="0.7"/>')
        lines.append(f'<text x="{xp:.1f}" y="{ry1+13}" font-family="DejaVu Sans, sans-serif" font-size="8" fill="#475569" text-anchor="middle">{dv}</text>')
    lines.append(f'<text x="{(rx0+rx1)/2}" y="{ry1+26}" font-family="DejaVu Sans, sans-serif" font-size="8.5" fill="#1e293b" text-anchor="middle">Factor-Base Degree d = |B|</text>')

    series_right = [
        (m4_dmac_width, "#7c3aed", "4,2", "C(4 + d_Mac(sym), 4) theoretical envelope"),
        (m4_sym_cols, "#2563eb", "3,0", "sym_semaev actual F4 peak cols (3,580 @ d=8)"),
        (m4_unsym_cols, "#b91c1c", "3,0", "unsym_semaev actual F4 peak cols"),
        (m4_mitm, "#15803d", "3,0", "Flat MITM d^ceil(4/2) = d^2 (64 @ d=8)"),
    ]
    for idx, (vals, col, dash, label) in enumerate(series_right):
        pts = " ".join(f"{map_rx(d):.1f},{map_ry(v):.1f}" for d, v in zip(ds, vals))
        dash_attr = "" if dash == "3,0" else f' stroke-dasharray="{dash}"'
        lines.append(f'<polyline fill="none" stroke="{col}" stroke-width="1.8"{dash_attr} points="{pts}"/>')
        for d, v in zip(ds, vals):
            lines.append(f'<circle cx="{map_rx(d):.1f}" cy="{map_ry(v):.1f}" r="2.5" fill="{col}"/>')
        ry_leg = ry0 + 12 + idx * 13
        lines.append(f'<line x1="{rx0+8}" y1="{ry_leg-3}" x2="{rx0+24}" y2="{ry_leg-3}" stroke="{col}" stroke-width="1.8"{dash_attr}/>')
        lines.append(f'<text x="{rx0+28}" y="{ry_leg}" font-family="DejaVu Sans, sans-serif" font-size="7.5" fill="#0f172a">{html.escape(label)}</text>')

    lines.append("</svg>\n")
    svg_text = "\n".join(lines)
    SVG_PATH.write_text(svg_text, encoding="utf-8")
    assert SVG_PATH.stat().st_size < 65536, "REPORT.svg >= 64 KiB"


def render_pdf() -> None:
    page_w, page_h = A4
    margin = 12 * mm
    content_w = page_w - 2 * margin

    pdfmetrics.registerFont(TTFont("DejaVu", "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf"))
    pdfmetrics.registerFontFamily(
        "DejaVu", normal="DejaVu", bold="DejaVu", italic="DejaVu", boldItalic="DejaVu"
    )
    styles = getSampleStyleSheet()
    base = ParagraphStyle(
        "Base", parent=styles["BodyText"], fontName="DejaVu", fontSize=7.4, leading=9.8,
        spaceAfter=3.0, textColor=colors.HexColor("#172033"),
    )
    h1 = ParagraphStyle(
        "H1", parent=base, fontName="DejaVu", fontSize=12.5, leading=15.5,
        spaceBefore=2, spaceAfter=5, keepWithNext=True, textColor=colors.HexColor("#0f172a"),
    )
    h2 = ParagraphStyle(
        "H2", parent=base, fontName="DejaVu", fontSize=9.8, leading=12.2,
        spaceBefore=6, spaceAfter=3, keepWithNext=True, textColor=colors.HexColor("#123d68"),
    )
    small = ParagraphStyle("Small", parent=base, fontSize=6.2, leading=7.8, spaceAfter=1.5)
    caption = ParagraphStyle(
        "Caption", parent=small, alignment=TA_CENTER, textColor=colors.HexColor("#475569"),
        spaceBefore=2, spaceAfter=4,
    )

    def fmt_inline(text: str) -> str:
        t = html.escape(text.strip())
        t = re.sub(r"\*\*(.+?)\*\*", r"<b>\1</b>", t)
        t = re.sub(r"`([^`]+)`", r"\1", t)
        t = re.sub(r"\[([^\]]+)\]\([^)]+\)", r"\1", t)
        return t

    md_lines = (ROOT / "REPORT.md").read_text(encoding="utf-8").splitlines()
    story: list = []
    i = 0
    while i < len(md_lines):
        line = md_lines[i].rstrip()
        if not line:
            i += 1
            continue
        if line.startswith("# "):
            story.append(Paragraph(fmt_inline(line[2:]), h1))
            i += 1
        elif line.startswith("## "):
            story.append(Paragraph(fmt_inline(line[3:]), h2))
            i += 1
        elif line.startswith("![") and "REPORT.svg" in line:
            drawing = svg2rlg(str(SVG_PATH))
            if drawing:
                scale = min(content_w / drawing.width, 1.0)
                drawing.width *= scale
                drawing.height *= scale
                drawing.scale(scale, scale)
                story.append(Spacer(1, 2))
                story.append(drawing)
                story.append(
                    Paragraph(
                        "Figure: Exact F4 solving-degree ladders across d in {2..8} and m = 4 Macaulay matrix width vs MITM [pcc:unverified].",
                        caption,
                    )
                )
            i += 1
        elif line.startswith("|"):
            rows = []
            while i < len(md_lines) and md_lines[i].startswith("|"):
                raw = [c.strip() for c in md_lines[i].strip().strip("|").split("|")]
                if all(set(c) <= set("-: ") for c in raw):
                    i += 1
                    continue
                rows.append([Paragraph(fmt_inline(c), small) for c in raw])
                i += 1
            if rows:
                ncols = len(rows[0])
                tbl = Table(rows, colWidths=[content_w / ncols] * ncols, repeatRows=1)
                tbl.setStyle(
                    TableStyle(
                        [
                            ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#e2e8f0")),
                            ("GRID", (0, 0), (-1, -1), 0.35, colors.HexColor("#cbd5e1")),
                            ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
                            ("LEFTPADDING", (0, 0), (-1, -1), 2.5),
                            ("RIGHTPADDING", (0, 0), (-1, -1), 2.5),
                            ("TOPPADDING", (0, 0), (-1, -1), 1.8),
                            ("BOTTOMPADDING", (0, 0), (-1, -1), 1.8),
                        ]
                    )
                )
                story.append(tbl)
                story.append(Spacer(1, 3))
        elif line.startswith("- "):
            story.append(Paragraph("&bull; " + fmt_inline(line[2:]), base))
            i += 1
        else:
            story.append(Paragraph(fmt_inline(line), base))
            i += 1

    doc = BaseDocTemplate(
        str(PDF_PATH), pagesize=A4, leftMargin=margin, rightMargin=margin,
        topMargin=margin, bottomMargin=margin,
    )
    frame = Frame(margin, margin, content_w, page_h - 2 * margin, id="normal")
    doc.addPageTemplates([PageTemplate(id="main", frames=[frame])])
    doc.build(story)
    sz = PDF_PATH.stat().st_size
    print(f"Wrote {SVG_PATH} ({SVG_PATH.stat().st_size} B) and {PDF_PATH} ({sz} B)")
    assert sz < 65536, f"REPORT.pdf exceeds 64 KiB: {sz}"


def main() -> None:
    meas = json.loads(MEAS_PATH.read_text(encoding="utf-8"))
    generate_svg(meas)
    render_pdf()


if __name__ == "__main__":
    main()
