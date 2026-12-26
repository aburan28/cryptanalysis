#!/usr/bin/env python3
"""Render REPORT.svg and REPORT.pdf (< 64 KiB each) from results/measurements.json and REPORT.md.

Document-generation glue only: performs zero field arithmetic or claim validation.
"""
from __future__ import annotations

import html
import json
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
    retro = MEAS["panel2_retrodiction_rows"]
    deployed = [c for c in MEAS["panel2_deployed_curves"] if c["is_pairing"]]

    svg_w, svg_h = 740, 315
    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{svg_w}" height="{svg_h}" viewBox="0 0 {svg_w} {svg_h}">',
        '<rect width="100%" height="100%" fill="#ffffff"/>',
        f'<text x="{svg_w / 2:.1f}" y="18" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="11.0" font-weight="bold" fill="#0f172a">TOWER-EXTNFS-CALIBRATION-20261225: 6-Anchor Retrodiction &amp; Memory-Charged Recost</text>',
    ]

    # Panel A: Published-Record Retrodiction (Predicted vs Published log2 ops)
    pl_x0, pl_x1, p_y0, p_y1 = 48, 355, 40, 250
    pw = pl_x1 - pl_x0
    ph = p_y1 - p_y0

    def map_x_a(v: float) -> float:
        return pl_x0 + pw * ((v - 46.0) / (108.0 - 46.0))

    def map_y_a(v: float) -> float:
        return p_y0 + ph * (1.0 - (v - 46.0) / (108.0 - 46.0))

    lines.append(f'<text x="{(pl_x0 + pl_x1) / 2:.1f}" y="33" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="9.0" font-weight="bold" fill="#1e293b">A. Published-Record Retrodiction (max |Delta| = 3.44b &lt;= 5b)</text>')
    # +-5 bit shaded band around y = x
    band_pts = [
        (46.0, 51.0), (103.0, 108.0), (108.0, 108.0), (108.0, 103.0), (51.0, 46.0), (46.0, 46.0)
    ]
    bpoly = " ".join(f"{map_x_a(x):.1f},{map_y_a(y):.1f}" for x, y in band_pts)
    lines.append(f'<polygon points="{bpoly}" fill="#dbeafe" opacity="0.55"/>')
    lines.append(f'<line x1="{map_x_a(46.0):.1f}" y1="{map_y_a(46.0):.1f}" x2="{map_x_a(108.0):.1f}" y2="{map_y_a(108.0):.1f}" stroke="#2563eb" stroke-width="1.2" stroke-dasharray="3,2"/>')

    for gv in [50, 60, 70, 80, 90, 100]:
        yp = map_y_a(gv)
        xp = map_x_a(gv)
        lines.append(f'<line x1="{pl_x0}" y1="{yp:.1f}" x2="{pl_x1}" y2="{yp:.1f}" stroke="#e2e8f0" stroke-width="0.7"/>')
        lines.append(f'<text x="{pl_x0 - 4}" y="{yp + 3:.1f}" text-anchor="end" font-family="DejaVu Sans, sans-serif" font-size="7.5" fill="#475569">{gv}b</text>')
        lines.append(f'<text x="{xp:.1f}" y="{p_y1 + 12}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="7.5" fill="#475569">{gv}b</text>')
    lines.append(f'<text x="{(pl_x0 + pl_x1) / 2:.1f}" y="{p_y1 + 24}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="7.6" fill="#334155">Published log2(ops)</text>')

    short_labels = {
        "GFp6_422b_Gremy_2017": ("p^6 422b", 6, 10),
        "GFp6_521b_DeMicheli_2020": ("p^6 521b", -44, -6),
        "GFp2_595b_Barbulescu_2015": ("p^2 595b", 6, 3),
        "GFp3_593b_Guillevic_2016": ("p^3 593b", -46, -5),
        "GFp12_588b_exTNFS_bench": ("p^12 588b", 6, 12),
        "BN254_BD2019_anchor": ("BN254 BD19", -60, -6),
    }
    for r in retro:
        px = map_x_a(r["published_log2_ops"])
        py = map_y_a(r["predicted_log2_ops"])
        col = "#dc2626" if r["id"].startswith("BN254") else "#0f766e"
        lines.append(f'<circle cx="{px:.1f}" cy="{py:.1f}" r="3.4" fill="{col}" stroke="#ffffff" stroke-width="0.8"/>')
        lbl, dx, dy = short_labels[r["id"]]
        lines.append(f'<text x="{px + dx:.1f}" y="{py + dy:.1f}" font-family="DejaVu Sans, sans-serif" font-size="7.0" fill="#1e293b">{html.escape(lbl)}</text>')

    # Panel B: Deployed Pairing Curves (M0 Ops-Only, M1 Mesh, M2 AT vs Cold Rho)
    pr_x0, pr_x1 = 410, 725
    rw = pr_x1 - pr_x0

    def map_y_b(bits: float) -> float:
        v = max(80.0, min(210.0, bits))
        return p_y0 + ph * (1.0 - (v - 80.0) / (210.0 - 80.0))

    lines.append(f'<text x="{(pr_x0 + pr_x1) / 2:.1f}" y="33" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="9.0" font-weight="bold" fill="#1e293b">B. Deployed exTNFS Recost: M0 vs M1 Mesh vs M2 AT (bits)</text>')
    for gv in [90, 110, 128, 150, 170, 190, 200]:
        yp = map_y_b(gv)
        dash = ' stroke-dasharray="3,2"' if gv == 128 else ""
        stroke = "#94a3b8" if gv == 128 else "#e2e8f0"
        lines.append(f'<line x1="{pr_x0}" y1="{yp:.1f}" x2="{pr_x1}" y2="{yp:.1f}" stroke="{stroke}" stroke-width="0.8"{dash}/>')
        lines.append(f'<text x="{pr_x0 - 4}" y="{yp + 3:.1f}" text-anchor="end" font-family="DejaVu Sans, sans-serif" font-size="7.5" fill="#475569">{gv}b</text>')

    group_w = rw / len(deployed)
    bar_w = 15.0
    for idx, c in enumerate(deployed):
        cx = pr_x0 + (idx + 0.5) * group_w
        m0 = c["sextnfs_m0_ops"]["median"]
        m1 = c["sextnfs_m1_mesh"]["median"]
        m2 = c["sextnfs_m2_at"]["median"]
        rho_b = min(206.0, c["cold_pollard_rho_bits"])

        bars = [
            (cx - bar_w - 2.0, m0, "#3b82f6"),
            (cx, m1, "#f59e0b"),
            (cx + bar_w + 2.0, m2, "#16a34a"),
        ]
        for bx, val, col in bars:
            yt = map_y_b(val)
            bh = p_y1 - yt
            lines.append(f'<rect x="{bx - bar_w/2:.1f}" y="{yt:.1f}" width="{bar_w:.1f}" height="{bh:.1f}" fill="{col}" rx="1.5"/>')
            lines.append(f'<text x="{bx:.1f}" y="{yt - 2.5:.1f}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="6.4" fill="#0f172a">{val:.0f}</text>')

        # Cold rho diamond marker (for curves <= 200b)
        if c["cold_pollard_rho_bits"] <= 205.0:
            yr = map_y_b(rho_b)
            lines.append(f'<line x1="{cx - 26:.1f}" y1="{yr:.1f}" x2="{cx + 26:.1f}" y2="{yr:.1f}" stroke="#dc2626" stroke-width="1.6"/>')
        lines.append(f'<text x="{cx:.1f}" y="{p_y1 + 12}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="7.6" font-weight="bold" fill="#0f172a">{html.escape(c["curve_id"])}</text>')
        ram_exp = c["sextnfs_m0_ops"]["log2_ram_tib"]
        lines.append(f'<text x="{cx:.1f}" y="{p_y1 + 22}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="6.6" fill="#475569">RAM 2^{ram_exp:.0f}T</text>')

    # Legend
    leg = [
        ("#0f766e", "Published GF(p^n) records"),
        ("#dc2626", "BN254 BD2019 / Cold Rho line"),
        ("#3b82f6", "M0 Ops-only"),
        ("#f59e0b", "M1 Mesh sqrt(M)*T"),
        ("#16a34a", "M2 AT M*T"),
    ]
    lx = 26
    for col, lbl in leg:
        lines.append(f'<rect x="{lx}" y="291" width="9" height="8" fill="{col}" rx="1.5"/>')
        lines.append(f'<text x="{lx + 12}" y="298" font-family="DejaVu Sans, sans-serif" font-size="7.5" fill="#334155">{html.escape(lbl)}</text>')
        lx += 140 if len(lbl) > 18 else 112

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
    base = ParagraphStyle("Base", parent=styles["BodyText"], fontName="DejaVu", fontSize=6.4, leading=8.3, spaceAfter=2.0, textColor=colors.HexColor("#172033"))
    h1 = ParagraphStyle("H1", parent=base, fontSize=10.3, leading=12.6, spaceBefore=1, spaceAfter=2.8, textColor=colors.HexColor("#0f172a"))
    h2 = ParagraphStyle("H2", parent=base, fontSize=8.2, leading=10.0, spaceBefore=3.8, spaceAfter=1.4, textColor=colors.HexColor("#123d68"))
    tc = ParagraphStyle("TC", parent=base, fontSize=4.6, leading=5.7, spaceAfter=0)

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
