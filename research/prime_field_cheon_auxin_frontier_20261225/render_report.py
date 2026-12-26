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
    p1 = {(r["family"], r["bits"], r["arm"]): r for r in MEAS["panel1_rows"]}
    p2 = {c["curve_id"]: c for c in MEAS["panel2_curves"]}

    svg_w, svg_h = 740, 315
    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{svg_w}" height="{svg_h}" viewBox="0 0 {svg_w} {svg_h}">',
        '<rect width="100%" height="100%" fill="#ffffff"/>',
        f'<text x="{svg_w / 2:.1f}" y="19" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="11.2" font-weight="bold" fill="#0f172a">CHEON-AUXIN-FRONTIER-20261225: Step Scaling (24b-40b) &amp; Deployed Supply-Capped Frontier</text>',
    ]

    # Panel A: log2(total steps) vs bits (24..40)
    pl_x0, pl_x1, p_y0, p_y1 = 50, 355, 42, 255
    pw = pl_x1 - pl_x0
    ph = p_y1 - p_y0
    bits_list = [24, 28, 32, 36, 40]

    def map_x_left(b: float) -> float:
        return pl_x0 + pw * ((b - 23.2) / (40.8 - 23.2))

    def map_y_left(l2: float) -> float:
        v = max(6.0, min(21.5, l2))
        return p_y0 + ph * (1.0 - (v - 6.0) / (21.5 - 6.0))

    lines.append(f'<text x="{(pl_x0 + pl_x1) / 2:.1f}" y="35" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="9.3" font-weight="bold" fill="#1e293b">A. Measured log2(Steps) vs Group Bits (slope 0.24-0.31 vs 0.50)</text>')
    for gv in [8, 12, 16, 20]:
        yp = map_y_left(gv)
        lines.append(f'<line x1="{pl_x0}" y1="{yp:.1f}" x2="{pl_x1}" y2="{yp:.1f}" stroke="#e2e8f0" stroke-width="0.9"/>')
        lines.append(f'<text x="{pl_x0 - 4}" y="{yp + 3:.1f}" text-anchor="end" font-family="DejaVu Sans, sans-serif" font-size="8" fill="#475569">2^{gv}</text>')
    for b in bits_list:
        xp = map_x_left(b)
        lines.append(f'<text x="{xp:.1f}" y="{p_y1 + 13}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="8" fill="#0f172a">{b}b</text>')

    series_a = [
        ("Cold rho (0.49)", "#64748b", "3,2", [(b, math.log2(p1[("planted_r_minus_1", b, "cyclefree_pollard_rho")]["mean_total_steps"])) for b in bits_list]),
        ("Safe null d=2 (0.51)", "#dc2626", "", [(b, math.log2(p1[("safe_prime_null", b, "cheon_rm1_null_d2")]["mean_total_steps"])) for b in bits_list]),
        ("Cheon r+1 BSGS (0.31)", "#f59e0b", "", [(b, math.log2(p1[("planted_r_plus_1", b, "cheon_rp1_bsgs")]["mean_total_steps"])) for b in bits_list]),
        ("Cheon r-1 DP (0.28)", "#2563eb", "", [(b, math.log2(p1[("planted_r_minus_1", b, "cheon_rm1_dp_d_half")]["mean_total_steps"])) for b in bits_list]),
        ("Cheon CRT (0.24)", "#16a34a", "", [(b, math.log2(p1[("planted_r_minus_1", b, "cheon_rm1_crt_composed")]["mean_total_steps"])) for b in bits_list]),
    ]
    for _lbl, col, dash, pts in series_a:
        poly = " ".join(f"{map_x_left(b):.1f},{map_y_left(v):.1f}" for b, v in pts)
        da = f' stroke-dasharray="{dash}"' if dash else ""
        lines.append(f'<polyline fill="none" stroke="{col}" stroke-width="1.9"{da} points="{poly}"/>')
        for b, v in pts:
            lines.append(f'<circle cx="{map_x_left(b):.1f}" cy="{map_y_left(v):.1f}" r="2.5" fill="{col}"/>')

    # Panel B: Supply-capped frontier gain_bits vs log2(D_max) on 256-bit deployed curves
    pr_x0, pr_x1 = 415, 725
    rw = pr_x1 - pr_x0
    caps = [0, 10, 20, 30, 40, 60, 80]

    def map_x_right(cap: float) -> float:
        return pr_x0 + rw * ((cap + 2.0) / 84.0)

    def map_y_right(gain: float) -> float:
        v = max(0.0, min(44.0, gain))
        return p_y0 + ph * (1.0 - v / 44.0)

    lines.append(f'<text x="{(pr_x0 + pr_x1) / 2:.1f}" y="35" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="9.3" font-weight="bold" fill="#1e293b">B. Deployed Cheon Bit Gain vs Supply Cap D_max (0b Cold)</text>')
    for gv in [0, 10, 20, 30, 40]:
        yp = map_y_right(gv)
        lines.append(f'<line x1="{pr_x0}" y1="{yp:.1f}" x2="{pr_x1}" y2="{yp:.1f}" stroke="#e2e8f0" stroke-width="0.9"/>')
        lines.append(f'<text x="{pr_x0 - 4}" y="{yp + 3:.1f}" text-anchor="end" font-family="DejaVu Sans, sans-serif" font-size="8" fill="#475569">{gv}b</text>')
    for cap in [0, 20, 40, 60, 80]:
        xp = map_x_right(cap)
        lbl = "1" if cap == 0 else f"2^{cap}"
        lines.append(f'<text x="{xp:.1f}" y="{p_y1 + 13}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="8" fill="#0f172a">{lbl}</text>')

    # Shaded realistic KZG SRS region (D_max <= 2^30)
    x_srs = map_x_right(30)
    lines.append(f'<rect x="{map_x_right(0):.1f}" y="{p_y0}" width="{x_srs - map_x_right(0):.1f}" height="{ph}" fill="#eff6ff" opacity="0.55"/>')
    lines.append(f'<text x="{(map_x_right(0) + x_srs) / 2:.1f}" y="{p_y0 + 11}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="7.2" fill="#1d4ed8">SRS cap &lt;= 2^30</text>')

    series_b = [
        ("BLS12-381", "#2563eb", ""),
        ("P-256", "#0ea5e9", "4,2"),
        ("secp256k1", "#f97316", ""),
        ("Curve25519", "#16a34a", ""),
        ("P-384 (bound)", "#9333ea", "2,2"),
    ]
    for cid_lbl, col, dash in series_b:
        cid = cid_lbl.split()[0]
        rows = {fr["dmax_log2"]: fr["frontier_gain_bits"] for fr in p2[cid]["frontier_rows"]}
        pts = [(cap, rows[cap]) for cap in caps]
        poly = " ".join(f"{map_x_right(cap):.1f},{map_y_right(g):.1f}" for cap, g in pts)
        da = f' stroke-dasharray="{dash}"' if dash else ""
        lines.append(f'<polyline fill="none" stroke="{col}" stroke-width="1.9"{da} points="{poly}"/>')
        for cap, g in pts:
            lines.append(f'<circle cx="{map_x_right(cap):.1f}" cy="{map_y_right(g):.1f}" r="2.4" fill="{col}"/>')

    # Compact two-row legend
    lx = 16
    for lbl, col, _, _ in series_a[:3]:
        lines.append(f'<rect x="{lx}" y="279" width="8" height="7" fill="{col}" rx="1"/>')
        lines.append(f'<text x="{lx + 11}" y="286" font-family="DejaVu Sans, sans-serif" font-size="7.3" fill="#334155">{html.escape(lbl)}</text>')
        lx += 116
    lx = 16
    for lbl, col, _, _ in series_a[3:]:
        lines.append(f'<rect x="{lx}" y="295" width="8" height="7" fill="{col}" rx="1"/>')
        lines.append(f'<text x="{lx + 11}" y="302" font-family="DejaVu Sans, sans-serif" font-size="7.3" fill="#334155">{html.escape(lbl)}</text>')
        lx += 128

    lx = 390
    for lbl, col, _ in series_b[:3]:
        lines.append(f'<rect x="{lx}" y="279" width="8" height="7" fill="{col}" rx="1"/>')
        lines.append(f'<text x="{lx + 11}" y="286" font-family="DejaVu Sans, sans-serif" font-size="7.3" fill="#334155">{html.escape(lbl)}</text>')
        lx += 108
    lx = 390
    for lbl, col, _ in series_b[3:]:
        lines.append(f'<rect x="{lx}" y="295" width="8" height="7" fill="{col}" rx="1"/>')
        lines.append(f'<text x="{lx + 11}" y="302" font-family="DejaVu Sans, sans-serif" font-size="7.3" fill="#334155">{html.escape(lbl)}</text>')
        lx += 116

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
    base = ParagraphStyle("Base", parent=styles["BodyText"], fontName="DejaVu", fontSize=6.6, leading=8.6, spaceAfter=2.2, textColor=colors.HexColor("#172033"))
    h1 = ParagraphStyle("H1", parent=base, fontSize=10.5, leading=13.0, spaceBefore=1, spaceAfter=3.0, textColor=colors.HexColor("#0f172a"))
    h2 = ParagraphStyle("H2", parent=base, fontSize=8.4, leading=10.4, spaceBefore=4.0, spaceAfter=1.6, textColor=colors.HexColor("#123d68"))
    tc = ParagraphStyle("TC", parent=base, fontSize=4.7, leading=5.8, spaceAfter=0)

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
                    ("LEFTPADDING", (0, 0), (-1, -1), 1.3),
                    ("RIGHTPADDING", (0, 0), (-1, -1), 1.3),
                    ("TOPPADDING", (0, 0), (-1, -1), 1.1),
                    ("BOTTOMPADDING", (0, 0), (-1, -1), 1.1),
                ]))
                story.append(tbl)
                story.append(Spacer(1, 2.5))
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
