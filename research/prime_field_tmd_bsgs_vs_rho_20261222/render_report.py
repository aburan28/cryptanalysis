#!/usr/bin/env python3
"""Render REPORT.svg and REPORT.pdf (< 64 KiB) from results/measurements.json and REPORT.md.

Document-generation glue only: performs zero curve arithmetic, research
measurement, or claim validation. Requires reportlab and svglib.
"""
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
DATA = json.loads((ROOT / "results" / "measurements.json").read_text())
OUT_SVG = ROOT / "REPORT.svg"
OUT_PDF = ROOT / "REPORT.pdf"


def pooled_rows():
    by_ca = {}
    for cell in DATA["cells"]:
        by_ca.setdefault((cell["curve"], cell["arm"]), []).append(cell)
    return by_ca


def build_svg():
    by_ca = pooled_rows()
    w, h = 760, 310
    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">',
        '<rect width="100%" height="100%" fill="#ffffff"/>',
        '<text x="380" y="22" font-family="DejaVu Sans, sans-serif" font-size="13" font-weight="bold" text-anchor="middle" fill="#0f172a">TMD-BSGS-VS-RHO-20261222: Cold Memory-Time Tradeoff and Rho Setup Crossover</text>',
    ]

    # Left panel: T(M)/sqrt(n) vs c_M (log2 x-axis from 1/16 to 4)
    lx0, ly0, lw, lh = 58, 52, 305, 200
    parts.append(f'<rect x="{lx0}" y="{ly0}" width="{lw}" height="{lh}" fill="#f8fafc" stroke="#cbd5e1"/>')
    parts.append(f'<text x="{lx0 + lw/2}" y="{ly0 - 8}" font-family="DejaVu Sans, sans-serif" font-size="10" font-weight="bold" text-anchor="middle" fill="#123d68">BSGS T/sqrt(n) vs c_M (Theory vs c26)</text>')

    c_ms = [1 / 16, 1 / 4, 1, 4]
    arm_names = ["bsgs_m1_16", "bsgs_m1_4", "bsgs_m1", "bsgs_m4"]
    x_map = lambda cm: lx0 + 25 + (math.log2(cm) + 4) / 6.0 * (lw - 50)
    y_map = lambda val: ly0 + lh - 18 - (val / 9.5) * (lh - 34)

    for yt in [0, 2, 4, 6, 8]:
        yy = y_map(yt)
        parts.append(f'<line x1="{lx0}" y1="{yy:.1f}" x2="{lx0+lw}" y2="{yy:.1f}" stroke="#e2e8f0" stroke-width="0.8"/>')
        parts.append(f'<text x="{lx0-6}" y="{yy+3:.1f}" font-family="DejaVu Sans, sans-serif" font-size="8.5" text-anchor="end" fill="#475569">{yt}</text>')

    for cm, lbl in zip(c_ms, ["1/16", "1/4", "1", "4"]):
        xx = x_map(cm)
        parts.append(f'<text x="{xx:.1f}" y="{ly0+lh+13}" font-family="DejaVu Sans, sans-serif" font-size="8.5" text-anchor="middle" fill="#475569">{lbl}</text>')
    parts.append(f'<text x="{lx0+lw/2}" y="{ly0+lh+28}" font-family="DejaVu Sans, sans-serif" font-size="9" text-anchor="middle" fill="#334155">Memory factor c_M = M / sqrt(n)</text>')

    # Theory curve: c_M + 1/(2*c_M)
    t_pts = []
    for i in range(41):
        cm = 2 ** (-4 + 6 * i / 40.0)
        val = cm + 0.5 / cm
        t_pts.append(f"{x_map(cm):.1f},{y_map(val):.1f}")
    parts.append(f'<polyline fill="none" stroke="#94a3b8" stroke-width="1.6" stroke-dasharray="4,3" points="{" ".join(t_pts)}"/>')

    # c26 empirical BSGS points
    e_pts = []
    for cm, arm in zip(c_ms, arm_names):
        cs = by_ca[("c26", arm)]
        cmean = sum(x["c_mean"] for x in cs) / len(cs)
        px, py = x_map(cm), y_map(cmean)
        e_pts.append(f"{px:.1f},{py:.1f}")
        parts.append(f'<circle cx="{px:.1f}" cy="{py:.1f}" r="4" fill="#0369a1"/>')
        parts.append(f'<text x="{px:.1f}" y="{py-8:.1f}" font-family="DejaVu Sans, sans-serif" font-size="8" text-anchor="middle" fill="#0369a1">{cmean:.2f}</text>')
    parts.append(f'<polyline fill="none" stroke="#0369a1" stroke-width="2" points="{" ".join(e_pts)}"/>')

    # c26 rho horizontal line (steps/sqrt(n))
    rho_c26 = sum(x["c_mean"] for x in by_ca[("c26", "cyclefree_pollard_rho")]) / 2
    ry = y_map(rho_c26)
    parts.append(f'<line x1="{lx0}" y1="{ry:.1f}" x2="{lx0+lw}" y2="{ry:.1f}" stroke="#dc2626" stroke-width="1.6" stroke-dasharray="6,3"/>')
    parts.append(f'<text x="{lx0+lw-6}" y="{ry-5:.1f}" font-family="DejaVu Sans, sans-serif" font-size="8" text-anchor="end" fill="#dc2626">rho c26 = {rho_c26:.2f}</text>')

    # Right panel: Cold ops30 ratio (BSGS / rho) across 20..26 bits
    rx0, ry0, rw, rh = 420, 52, 315, 200
    parts.append(f'<rect x="{rx0}" y="{ry0}" width="{rw}" height="{rh}" fill="#f8fafc" stroke="#cbd5e1"/>')
    parts.append(f'<text x="{rx0 + rw/2}" y="{ry0 - 8}" font-family="DejaVu Sans, sans-serif" font-size="10" font-weight="bold" text-anchor="middle" fill="#123d68">Cold ops30 Ratio (BSGS / rho) vs Bits</text>')

    curves = [("c20", 20), ("c22", 22), ("c24", 24), ("c26", 26)]
    bx_map = lambda b: rx0 + 30 + (b - 20) / 6.0 * (rw - 60)
    by_map = lambda r: ry0 + rh - 18 - (r / 2.5) * (rh - 34)

    for yt in [0.0, 0.5, 1.0, 1.5, 2.0, 2.5]:
        yy = by_map(yt)
        sw = "1.4" if yt == 1.0 else "0.8"
        col = "#dc2626" if yt == 1.0 else "#e2e8f0"
        dash = ' stroke-dasharray="5,3"' if yt == 1.0 else ""
        parts.append(f'<line x1="{rx0}" y1="{yy:.1f}" x2="{rx0+rw}" y2="{yy:.1f}" stroke="{col}" stroke-width="{sw}"{dash}/>')
        parts.append(f'<text x="{rx0-6}" y="{yy+3:.1f}" font-family="DejaVu Sans, sans-serif" font-size="8.5" text-anchor="end" fill="#475569">{yt:.1f}x</text>')

    for cv, bits in curves:
        xx = bx_map(bits)
        parts.append(f'<text x="{xx:.1f}" y="{ry0+rh+13}" font-family="DejaVu Sans, sans-serif" font-size="8.5" text-anchor="middle" fill="#475569">{bits}b</text>')
    parts.append(f'<text x="{rx0+rw/2}" y="{ry0+rh+28}" font-family="DejaVu Sans, sans-serif" font-size="9" text-anchor="middle" fill="#334155">Prime field bit-length</text>')

    series = [
        ("bsgs_m1_16", "#7c3aed", "1/16"),
        ("bsgs_m1_4", "#0284c7", "1/4"),
        ("bsgs_m1", "#059669", "1"),
    ]
    for arm, col, label in series:
        pts = []
        for cv, bits in curves:
            rho_ops = sum(x["mean_ops30"] for x in by_ca[(cv, "cyclefree_pollard_rho")]) / 2
            b_ops = sum(x["mean_ops30"] for x in by_ca[(cv, arm)]) / 2
            ratio = b_ops / rho_ops
            px, py = bx_map(bits), by_map(ratio)
            pts.append(f"{px:.1f},{py:.1f}")
            parts.append(f'<circle cx="{px:.1f}" cy="{py:.1f}" r="3.5" fill="{col}"/>')
            if bits == 26:
                parts.append(f'<text x="{px+6:.1f}" y="{py+3:.1f}" font-family="DejaVu Sans, sans-serif" font-size="8" fill="{col}">{label} ({ratio:.2f}x)</text>')
        parts.append(f'<polyline fill="none" stroke="{col}" stroke-width="2" points="{" ".join(pts)}"/>')

    # Footer caption
    parts.append('<text x="380" y="298" font-family="DejaVu Sans, sans-serif" font-size="8" text-anchor="middle" fill="#64748b">Pooled Stream A + A\' (n=96 solves/cell, 1,920/1,920 exact [x]G==Q). Falsifier TRIGGERED by bsgs_m1_4 at 24b and 26b due to rho cold setup overhead.</text>')
    parts.append("</svg>")
    OUT_SVG.write_text("\n".join(parts))


def inline(text: str) -> str:
    text = text.strip()
    text = html.escape(text)
    codes: list[str] = []
    def stash(m):
        codes.append(f'<font face="DejaVu">{m.group(1)}</font>')
        return f"\x00CODE{len(codes)-1}\x00"
    text = re.sub(r"`([^`]+)`", stash, text)
    text = re.sub(r"\*\*(.+?)\*\*", r"<b>\1</b>", text)
    text = re.sub(r"\*([^*]+?)\*", r"<i>\1</i>", text)
    for i, c in enumerate(codes):
        text = text.replace(f"\x00CODE{i}\x00", c)
    return text


def build_pdf():
    page_w, page_h = A4
    margin = 13 * mm
    content_w = page_w - 2 * margin
    pdfmetrics.registerFont(TTFont("DejaVu", "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf"))
    pdfmetrics.registerFontFamily("DejaVu", normal="DejaVu", bold="DejaVu", italic="DejaVu", boldItalic="DejaVu")

    styles = getSampleStyleSheet()
    base = ParagraphStyle("Base", parent=styles["BodyText"], fontName="DejaVu", fontSize=7.4, leading=10.0, spaceAfter=3.2, textColor=colors.HexColor("#172033"))
    h1 = ParagraphStyle("H1", parent=base, fontSize=13.5, leading=16.5, spaceBefore=2, spaceAfter=5, textColor=colors.HexColor("#0f172a"))
    h2 = ParagraphStyle("H2", parent=base, fontSize=10.0, leading=12.8, spaceBefore=6, spaceAfter=3, textColor=colors.HexColor("#123d68"))
    cell_st = ParagraphStyle("Cell", parent=base, fontSize=5.8, leading=7.1, spaceAfter=0)
    caption = ParagraphStyle("Cap", parent=base, fontSize=6.6, leading=8.4, alignment=TA_CENTER, textColor=colors.HexColor("#475569"), spaceAfter=4)

    story = []
    md_lines = (ROOT / "REPORT.md").read_text().splitlines()
    in_table = False
    table_rows = []
    svg_inserted = False

    def flush_table():
        nonlocal table_rows
        if not table_rows:
            return
        parsed = [[Paragraph(inline(c), cell_st) for c in row] for row in table_rows]
        ncols = len(parsed[0])
        col_w = [content_w / ncols] * ncols
        t = Table(parsed, colWidths=col_w, repeatRows=1)
        t.setStyle(TableStyle([
            ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#e2e8f0")),
            ("GRID", (0, 0), (-1, -1), 0.35, colors.HexColor("#cbd5e1")),
            ("VALIGN", (0, 0), (-1, -1), "TOP"),
            ("LEFTPADDING", (0, 0), (-1, -1), 2.5),
            ("RIGHTPADDING", (0, 0), (-1, -1), 2.5),
            ("TOPPADDING", (0, 0), (-1, -1), 2.0),
            ("BOTTOMPADDING", (0, 0), (-1, -1), 2.0),
        ]))
        story.append(t)
        story.append(Spacer(1, 3))
        table_rows = []

    for line in md_lines:
        s = line.strip()
        if s.startswith("|") and s.endswith("|"):
            cells = [c.strip() for c in s.strip("|").split("|")]
            if all(set(c) <= set("-: ") for c in cells):
                continue
            in_table = True
            table_rows.append(cells)
            continue
        if in_table:
            flush_table()
            in_table = False
        if not s:
            continue
        if s.startswith("# "):
            story.append(Paragraph(inline(s[2:]), h1))
        elif s.startswith("## "):
            if not svg_inserted and s.startswith("## 2."):
                drw = svg2rlg(str(OUT_SVG))
                scale = content_w / drw.width
                drw.width *= scale
                drw.height *= scale
                drw.scale(scale, scale)
                story.append(drw)
                story.append(Paragraph("Figure 1. Cold BSGS memory-time curve vs cyclefree_pollard_rho (20-26 bits, W=16).", caption))
                svg_inserted = True
            story.append(Paragraph(inline(s[3:]), h2))
        elif s.startswith("- ") or s.startswith("* "):
            story.append(Paragraph("&bull; " + inline(s[2:]), base))
        else:
            story.append(Paragraph(inline(s), base))
    if in_table:
        flush_table()

    doc = BaseDocTemplate(str(OUT_PDF), pagesize=A4, leftMargin=margin, rightMargin=margin, topMargin=margin, bottomMargin=margin)
    doc.addPageTemplates([PageTemplate(id="main", frames=[Frame(margin, margin, content_w, page_h - 2 * margin, id="f")])])
    doc.build(story)


if __name__ == "__main__":
    build_svg()
    build_pdf()
    print(f"REPORT.svg: {OUT_SVG.stat().st_size} bytes")
    print(f"REPORT.pdf: {OUT_PDF.stat().st_size} bytes")
