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
    p1 = {(r["m"], r["w"], r["family"], r["modulus"]): r for r in MEAS["panel1_rows"]}
    p2 = {(r["m"], r["w"], r["arm"], r["modulus"]): r for r in MEAS["panel2_rows"]}

    svg_w, svg_h = 740, 310
    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{svg_w}" height="{svg_h}" viewBox="0 0 {svg_w} {svg_h}">',
        '<rect width="100%" height="100%" fill="#ffffff"/>',
        f'<text x="{svg_w / 2:.1f}" y="19" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="11.5" font-weight="bold" fill="#0f172a">LHW-MODULAR-FILTER-PRICE-20261223: Mersenne Folding G_M/M vs E2E Prime-Order E(F_p) ops30</text>',
    ]

    # Panel A: G_M / M vs log2(M) for Mersenne (32,4), Mersenne (32,5), Fermat (32,4), Prime (32,4)
    pl_x0, pl_x1, p_y0, p_y1 = 50, 355, 42, 256
    pw = pl_x1 - pl_x0
    ph = p_y1 - p_y0

    def map_x_left(mod_val: int) -> float:
        lx = math.log2(mod_val)
        return pl_x0 + pw * ((lx - 3.8) / (12.2 - 3.8))

    def map_y_left(frac: float) -> float:
        v = max(0.0, min(1.08, frac))
        return p_y0 + ph * (1.0 - v / 1.08)

    lines.append(f'<text x="{(pl_x0 + pl_x1) / 2:.1f}" y="35" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="9.5" font-weight="bold" fill="#1e293b">A. Residue-Image Ratio G_M / M at m=32</text>')
    for gv in [0.0, 0.2, 0.4, 0.6, 0.8, 1.0]:
        yp = map_y_left(gv)
        col = "#94a3b8" if gv == 1.0 else "#e2e8f0"
        dash = ' stroke-dasharray="3,2"' if gv == 1.0 else ""
        lines.append(f'<line x1="{pl_x0}" y1="{yp:.1f}" x2="{pl_x1}" y2="{yp:.1f}" stroke="{col}" stroke-width="0.9"{dash}/>')
        lines.append(f'<text x="{pl_x0 - 4}" y="{yp + 3:.1f}" text-anchor="end" font-family="DejaVu Sans, sans-serif" font-size="8" fill="#475569">{gv:.1f}</text>')

    for m_tick in [15, 63, 255, 1023, 4095]:
        xp = map_x_left(m_tick)
        lines.append(f'<text x="{xp:.1f}" y="{p_y1 + 13}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="8" fill="#0f172a">{m_tick}</text>')

    mersenne_ms = [15, 31, 63, 127, 255, 511, 1023, 4095]
    fermat_ms = [17, 33, 65, 129, 257]
    prime_ms = [17, 31, 61, 127, 251, 509, 1021]

    series_a = [
        ("Mersenne (32,4)", "#2563eb", [(m, p1[(32, 4, "mersenne", m)]["g_m_over_m"]) for m in mersenne_ms]),
        ("Mersenne (32,5)", "#0ea5e9", [(m, p1[(32, 5, "mersenne", m)]["g_m_over_m"]) for m in mersenne_ms]),
        ("Fermat (32,4)", "#f59e0b", [(m, p1[(32, 4, "fermat", m)]["g_m_over_m"]) for m in fermat_ms]),
        ("Odd prime (32,4)", "#64748b", [(m, p1[(32, 4, "prime", m)]["g_m_over_m"]) for m in prime_ms]),
    ]
    for _lbl, col, pts in series_a:
        poly = " ".join(f"{map_x_left(m):.1f},{map_y_left(v):.1f}" for m, v in pts)
        lines.append(f'<polyline fill="none" stroke="{col}" stroke-width="1.9" points="{poly}"/>')
        for m, v in pts:
            lines.append(f'<circle cx="{map_x_left(m):.1f}" cy="{map_y_left(v):.1f}" r="2.6" fill="{col}"/>')

    # Panel B: E2E ops30 across the 5 Panel 2 regimes (log10 ops30)
    pr_x0, pr_x1 = 415, 725
    rw = pr_x1 - pr_x0
    ry_min, ry_max = 2.8, 6.5

    def map_y_right(val: float) -> float:
        lv = max(ry_min, min(ry_max, math.log10(max(val, 1.0))))
        return p_y0 + ph * (1.0 - (lv - ry_min) / (ry_max - ry_min))

    lines.append(f'<text x="{(pr_x0 + pr_x1) / 2:.1f}" y="35" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="9.5" font-weight="bold" fill="#1e293b">B. E2E Prime-Order E(F_p) Mean ops30 (log scale)</text>')
    for gv, lbl in [(1e3, "1k"), (1e4, "10k"), (1e5, "100k"), (1e6, "1M")]:
        yp = map_y_right(gv)
        lines.append(f'<line x1="{pr_x0}" y1="{yp:.1f}" x2="{pr_x1}" y2="{yp:.1f}" stroke="#e2e8f0" stroke-width="0.9"/>')
        lines.append(f'<text x="{pr_x0 - 4}" y="{yp + 3:.1f}" text-anchor="end" font-family="DejaVu Sans, sans-serif" font-size="8" fill="#475569">{lbl}</text>')

    regimes = [(20, 4), (24, 4), (24, 5), (32, 4), (32, 5)]
    arms_b = [
        ("planted_visible (M=255)", "planted_visible_mod_M_rep", 255, "#16a34a"),
        ("coppersmith_mitm", "coppersmith_split_mitm", 0, "#2563eb"),
        ("group_guess (M=63)", "group_mod_M_rep_guess", 63, "#f97316"),
        ("group_guess (M=255)", "group_mod_M_rep_guess", 255, "#dc2626"),
        ("pollard_rho (W=16)", "cyclefree_pollard_rho", 0, "#64748b"),
    ]
    gw = rw / len(regimes)
    bw = 9.0
    for gi, (m, w) in enumerate(regimes):
        cx = pr_x0 + (gi + 0.5) * gw
        lines.append(f'<text x="{cx:.1f}" y="{p_y1 + 13}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="8.2" fill="#0f172a">({m},{w})</text>')
        for ai, (_lbl, arm_key, mod_val, col) in enumerate(arms_b):
            val = p2[(m, w, arm_key, mod_val)]["mean_ops30"]
            bx = cx + (ai - 2.0) * (bw + 1.4) - bw / 2.0
            yt = map_y_right(val)
            lines.append(f'<rect x="{bx:.1f}" y="{yt:.1f}" width="{bw:.1f}" height="{p_y1 - yt:.1f}" fill="{col}" opacity="0.88" rx="1.1"/>')

    # Compact two-row legend
    lx = 24
    for lbl, col, _ in series_a:
        lines.append(f'<rect x="{lx}" y="278" width="9" height="7" fill="{col}" rx="1"/>')
        lines.append(f'<text x="{lx + 12}" y="285" font-family="DejaVu Sans, sans-serif" font-size="7.6" fill="#334155">{html.escape(lbl)}</text>')
        lx += 86
    lx = 376
    for lbl, _, _, col in arms_b[:3]:
        lines.append(f'<rect x="{lx}" y="278" width="9" height="7" fill="{col}" rx="1"/>')
        lines.append(f'<text x="{lx + 12}" y="285" font-family="DejaVu Sans, sans-serif" font-size="7.6" fill="#334155">{html.escape(lbl)}</text>')
        lx += 118
    lx = 376
    for lbl, _, _, col in arms_b[3:]:
        lines.append(f'<rect x="{lx}" y="294" width="9" height="7" fill="{col}" rx="1"/>')
        lines.append(f'<text x="{lx + 12}" y="301" font-family="DejaVu Sans, sans-serif" font-size="7.6" fill="#334155">{html.escape(lbl)}</text>')
        lx += 130

    lines.append("</svg>")
    SVG_OUT.write_text("\n".join(lines) + "\n", encoding="utf-8")


def inline_md(text: str) -> str:
    text = html.escape(text)
    text = re.sub(r"\*\*([^*]+)\*\*", r"<b>\1</b>", text)
    text = re.sub(r"`([^`]+)`", r"<font name='DejaVu' size='6.0'>\1</font>", text)
    return text


def render_pdf() -> None:
    pdfmetrics.registerFont(TTFont("DejaVu", "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf"))
    pdfmetrics.registerFontFamily("DejaVu", normal="DejaVu", bold="DejaVu", italic="DejaVu", boldItalic="DejaVu")

    styles = getSampleStyleSheet()
    base = ParagraphStyle("Base", parent=styles["BodyText"], fontName="DejaVu", fontSize=6.8, leading=8.9, spaceAfter=2.4, textColor=colors.HexColor("#172033"))
    h1 = ParagraphStyle("H1", parent=base, fontSize=10.8, leading=13.2, spaceBefore=1, spaceAfter=3.2, textColor=colors.HexColor("#0f172a"))
    h2 = ParagraphStyle("H2", parent=base, fontSize=8.6, leading=10.8, spaceBefore=4.2, spaceAfter=1.8, textColor=colors.HexColor("#123d68"))
    tc = ParagraphStyle("TC", parent=base, fontSize=4.9, leading=6.0, spaceAfter=0)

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
                story.append(Spacer(1, 3.0))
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
                    ("LEFTPADDING", (0, 0), (-1, -1), 1.4),
                    ("RIGHTPADDING", (0, 0), (-1, -1), 1.4),
                    ("TOPPADDING", (0, 0), (-1, -1), 1.2),
                    ("BOTTOMPADDING", (0, 0), (-1, -1), 1.2),
                ]))
                story.append(tbl)
                story.append(Spacer(1, 2.8))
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
