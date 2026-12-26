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
        f'<text x="{svg_w / 2:.1f}" y="19" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="10.4" font-weight="bold" fill="#0f172a">MONSKY-WASHNITZER-COLEMAN-HECKE-20261225: Kedlaya H1_MW, Coleman Integration &amp; X0(ell) Hecke Walks</text>',
    ]

    p_y0, p_y1 = 44, 248
    ph = p_y1 - p_y0

    # Panel A: Panel 1 Kedlaya H^1_MW exactness & v_p(1 - alpha_unit) dichotomy across p in [17..251]
    ax0, ax1 = 42, 242
    aw = ax1 - ax0
    lines.append(
        f'<text x="{(ax0 + ax1) / 2:.1f}" y="36" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="8.6" font-weight="bold" fill="#1e293b">A. Panel 1: Kedlaya H1_MW &amp; v_p(1-a)</text>'
    )

    def map_y_pct(v: float) -> float:
        cl = max(0.0, min(105.0, v))
        return p_y0 + ph * (1.0 - cl / 105.0)

    for gv in [0, 25, 50, 75, 100]:
        yp = map_y_pct(gv)
        col = "#94a3b8" if gv == 100 else "#e2e8f0"
        dash = ' stroke-dasharray="3,2"' if gv == 100 else ""
        lines.append(f'<line x1="{ax0}" y1="{yp:.1f}" x2="{ax1}" y2="{yp:.1f}" stroke="{col}" stroke-width="0.9"{dash}/>')
        lines.append(f'<text x="{ax0 - 4}" y="{yp + 3:.1f}" text-anchor="end" font-family="DejaVu Sans, sans-serif" font-size="7.2" fill="#475569">{gv}%</text>')

    p1_bars = [
        ("tr p3", 100.0 * MEAS["panel1_exact_tr_p3_matches"] / MEAS["panel1_total_curves"], "#0284c7"),
        ("det p3", 100.0 * MEAS["panel1_exact_det_p3_matches"] / MEAS["panel1_total_curves"], "#0ea5e9"),
        ("alpha", 100.0 * MEAS["panel1_exact_alpha_matches"] / MEAS["panel1_total_curves"], "#2563eb"),
        ("ord v=0", 100.0 * MEAS["panel1_ordinary_vp_zero_count"] / MEAS["panel1_ordinary_curves"], "#16a34a"),
        ("ano v=1", 100.0 * MEAS["panel1_anomalous_vp_one_count"] / MEAS["panel1_anomalous_curves"], "#dc2626"),
    ]
    gw1 = aw / len(p1_bars)
    bw1 = 22.0
    for idx, (lbl, val, col) in enumerate(p1_bars):
        cx = ax0 + (idx + 0.5) * gw1
        yt = map_y_pct(val)
        lines.append(f'<rect x="{cx - bw1 / 2:.1f}" y="{yt:.1f}" width="{bw1:.1f}" height="{p_y1 - yt:.1f}" fill="{col}" opacity="0.90" rx="1.2"/>')
        lines.append(f'<text x="{cx:.1f}" y="{yt - 3:.1f}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="6.8" fill="#0f172a">{val:.0f}%</text>')
        lines.append(f'<text x="{cx:.1f}" y="{p_y1 + 11}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="6.9" fill="#0f172a">{lbl}</text>')

    # Panel B: Panel 2 Coleman p-Adic Integration: Recovery vs Torsion Annihilation
    bx0, bx1 = 286, 488
    bw_tot = bx1 - bx0
    lines.append(
        f'<text x="{(bx0 + bx1) / 2:.1f}" y="36" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="8.6" font-weight="bold" fill="#1e293b">B. Panel 2: Coleman I_Col Signal (%)</text>'
    )
    for gv in [0, 25, 50, 75, 100]:
        yp = map_y_pct(gv)
        col = "#94a3b8" if gv == 100 else "#e2e8f0"
        dash = ' stroke-dasharray="3,2"' if gv == 100 else ""
        lines.append(f'<line x1="{bx0}" y1="{yp:.1f}" x2="{bx1}" y2="{yp:.1f}" stroke="{col}" stroke-width="0.9"{dash}/>')
        lines.append(f'<text x="{bx0 - 4}" y="{yp + 3:.1f}" text-anchor="end" font-family="DejaVu Sans, sans-serif" font-size="7.2" fill="#475569">{gv}%</text>')

    p2_bars = [
        ("E(Q) rec", 100.0 * MEAS["panel2_eq_control_recovery_rate"], "#16a34a"),
        ("Anom rec", 100.0 * MEAS["panel2_anomalous_recovery_rate"], "#059669"),
        ("Noise id", 100.0 * MEAS["panel2_noncanonical_noise_identity_matches"] / MEAS["panel2_noncanonical_evals_total"], "#2563eb"),
        ("Ord!=0", 100.0 * MEAS["panel2_ordinary_canonical_nonzero_count"] / MEAS["panel2_ordinary_canonical_evals"], "#dc2626"),
        ("MI*100", min(100.0, 100.0 * max(MEAS["panel2_rand_mi_bits"], MEAS["panel2_det_mi_bits"])), "#f59e0b"),
    ]
    gw2 = bw_tot / len(p2_bars)
    bw2 = 22.0
    for idx, (lbl, val, col) in enumerate(p2_bars):
        cx = bx0 + (idx + 0.5) * gw2
        yt = map_y_pct(val)
        h_bar = max(1.5, p_y1 - yt) if val == 0 else (p_y1 - yt)
        y_draw = p_y1 - h_bar if val == 0 else yt
        lines.append(f'<rect x="{cx - bw2 / 2:.1f}" y="{y_draw:.1f}" width="{bw2:.1f}" height="{h_bar:.1f}" fill="{col}" opacity="0.90" rx="1.2"/>')
        lbl_val = f"{val:.2f}%" if val < 1.0 else f"{val:.0f}%"
        lines.append(f'<text x="{cx:.1f}" y="{y_draw - 3:.1f}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="6.6" fill="#0f172a">{lbl_val}</text>')
        lines.append(f'<text x="{cx:.1f}" y="{p_y1 + 11}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="6.8" fill="#0f172a">{lbl}</text>')

    # Panel C: Panel 3 Hecke X_0(ell) E2E Overhead Ratio vs Direct W=16 Pollard Rho (12b..18b)
    cx0, cx1 = 532, 728
    cw = cx1 - cx0
    lines.append(
        f'<text x="{(cx0 + cx1) / 2:.1f}" y="36" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="8.6" font-weight="bold" fill="#1e293b">C. Panel 3: Hecke / Rho ops30</text>'
    )

    bench = MEAS["panel3_bench_rows"]
    max_r = max(max(r["ratio_transfer_l3"], r["ratio_walk_l3"], r["ratio_walk_l5"]) for r in bench)
    y_ceil = max(4.0, math.ceil(max_r + 0.5))

    def map_y_ratio(v: float) -> float:
        cl = max(0.0, min(y_ceil, v))
        return p_y0 + ph * (1.0 - cl / y_ceil)

    step = 1.0 if y_ceil <= 6.0 else 2.0
    gv = 0.0
    while gv <= y_ceil + 1e-9:
        yp = map_y_ratio(gv)
        col = "#dc2626" if abs(gv - 1.0) < 1e-6 else "#e2e8f0"
        dash = ' stroke-dasharray="3,2"' if abs(gv - 1.0) < 1e-6 else ""
        lines.append(f'<line x1="{cx0}" y1="{yp:.1f}" x2="{cx1}" y2="{yp:.1f}" stroke="{col}" stroke-width="0.9"{dash}/>')
        lines.append(f'<text x="{cx0 - 4}" y="{yp + 3:.1f}" text-anchor="end" font-family="DejaVu Sans, sans-serif" font-size="7.2" fill="#475569">{gv:.0f}x</text>')
        gv += step

    gw3 = cw / len(bench)
    bw3 = 10.0
    for idx, row in enumerate(bench):
        cx = cx0 + (idx + 0.5) * gw3
        lines.append(f'<text x="{cx:.1f}" y="{p_y1 + 11}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="7.4" fill="#0f172a">{row["bits"]}b</text>')
        series = [
            (row["ratio_transfer_l3"], "#0ea5e9"),
            (row["ratio_walk_l3"], "#2563eb"),
            (row["ratio_walk_l5"], "#dc2626"),
        ]
        for si, (val, col) in enumerate(series):
            bx = cx + (si - 1) * (bw3 + 2.0) - bw3 / 2.0
            yt = map_y_ratio(val)
            lines.append(f'<rect x="{bx:.1f}" y="{yt:.1f}" width="{bw3:.1f}" height="{p_y1 - yt:.1f}" fill="{col}" opacity="0.90" rx="1.0"/>')

    leg_items = [
        (38, "Kedlaya Exact", "#0284c7"),
        (132, "v_p(1-a)=0/1", "#16a34a"),
        (236, "E(Q)/Anom Ctrl", "#059669"),
        (344, "Ord Canon !=0", "#dc2626"),
        (444, "Iso3 Transfer", "#0ea5e9"),
        (536, "Hecke Walk l=3", "#2563eb"),
        (632, "Hecke Walk l=5", "#dc2626"),
    ]
    for lx, lbl, col in leg_items:
        lines.append(f'<rect x="{lx}" y="274" width="8" height="7" fill="{col}" rx="1"/>')
        lines.append(f'<text x="{lx + 11}" y="281" font-family="DejaVu Sans, sans-serif" font-size="7.1" fill="#334155">{html.escape(lbl)}</text>')

    lines.append(
        '<text x="370" y="303" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="7.2" fill="#475569">All numbers [pcc:unverified]. Panel 1: 56 curves mod p^3; Panel 2: 50 ord + 48 E(Q) + 24 anom; Panel 3: 624 isogenies, 640 E2E solves.</text>'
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
    h1 = ParagraphStyle("H1", parent=base, fontSize=10.0, leading=12.2, spaceBefore=1, spaceAfter=2.8, textColor=colors.HexColor("#0f172a"))
    h2 = ParagraphStyle("H2", parent=base, fontSize=8.2, leading=10.2, spaceBefore=3.8, spaceAfter=1.5, textColor=colors.HexColor("#123d68"))
    tc = ParagraphStyle("TC", parent=base, fontSize=4.8, leading=5.8, spaceAfter=0)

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
