#!/usr/bin/env python3
"""Generate REPORT.svg and render REPORT.md + REPORT.svg into REPORT.pdf (< 64 KiB each)."""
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
    w, h = 870, 290
    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">',
        '<rect width="100%" height="100%" fill="#f8fafc"/>',
        '<text x="435" y="18" font-family="DejaVu Sans, sans-serif" font-size="10.8" font-weight="bold" fill="#0f172a" text-anchor="middle">'
        'P1553-DIVISOR-KRYLOV-20261223: P1553 Schur-Hadamard TT Saturation, IDEA-056 L^2 Krylov Dimension &amp; 16..22b Cold ECDLP</text>',
    ]

    # Panel A (left): P1553 B=14 Middle-Cut Flat_{2|3} Rank across Hadamard Power Ladder
    ax0, ax1, ay0, ay1 = 42, 292, 42, 242
    lines.append(f'<rect x="{ax0}" y="{ay0}" width="{ax1-ax0}" height="{ay1-ay0}" fill="#ffffff" stroke="#cbd5e1" stroke-width="1"/>')
    lines.append(f'<text x="{(ax0+ax1)/2}" y="34" font-family="DejaVu Sans, sans-serif" font-size="8.4" font-weight="bold" fill="#1e3a8a" text-anchor="middle">A. P1553 B=14 TT Cut 2|3 Rank vs Power d</text>')

    tt_b14 = [c for c in meas["part1_p1553"]["tt_rank_cells"] if c["deck_b"] == 14]
    d_labels = ["d=1", "d=2", "d=3", "d=4", "d=6", "(p-1)/2", "M_R", "AP"]
    d_vals = [
        10.0,
        sum(c["hadamard_d2_ranks"][1] for c in tt_b14) / 2.0,
        sum(c["hadamard_d3_ranks"][1] for c in tt_b14) / 2.0,
        sum(c["hadamard_d4_ranks"][1] for c in tt_b14) / 2.0,
        sum(c["hadamard_d6_ranks"][1] for c in tt_b14) / 2.0,
        sum(c["hadamard_half_ranks"][1] for c in tt_b14) / 2.0,
        sum(c["postmask_xsmall_ranks"][1] for c in tt_b14) / 2.0,
        sum(c["postmask_ap_ranks"][1] for c in tt_b14) / 2.0,
    ]
    b2_ceil = 196.0

    def map_ay(rv: float) -> float:
        return ay1 - (min(rv, 210.0) / 210.0) * (ay1 - ay0)

    y_ceil = map_ay(b2_ceil)
    lines.append(f'<line x1="{ax0}" y1="{y_ceil:.1f}" x2="{ax1}" y2="{y_ceil:.1f}" stroke="#dc2626" stroke-width="1.1" stroke-dasharray="4,2"/>')
    lines.append(f'<text x="{ax0+4}" y="{y_ceil-3:.1f}" font-family="DejaVu Sans, sans-serif" font-size="6.7" fill="#dc2626">B^2 = 196 saturation ceiling</text>')
    for yv in [0, 50, 100, 150, 196]:
        yp = map_ay(yv)
        lines.append(f'<line x1="{ax0}" y1="{yp:.1f}" x2="{ax1}" y2="{yp:.1f}" stroke="#e2e8f0" stroke-width="0.6"/>')
        lines.append(f'<text x="{ax0-4}" y="{yp+2.5:.1f}" font-family="DejaVu Sans, sans-serif" font-size="6.7" fill="#475569" text-anchor="end">{yv}</text>')

    slot_w = (ax1 - ax0) / len(d_labels)
    bar_cols = ["#2563eb", "#3b82f6", "#6366f1", "#7c3aed", "#dc2626", "#b91c1c", "#0d9488", "#16a34a"]
    for i, (lbl, rv, col) in enumerate(zip(d_labels, d_vals, bar_cols)):
        cx = ax0 + (i + 0.5) * slot_w
        yp = map_ay(rv)
        bh = ay1 - yp
        lines.append(f'<rect x="{cx-9.5:.1f}" y="{yp:.1f}" width="19" height="{max(bh,1.5):.1f}" fill="{col}"/>')
        lines.append(f'<text x="{cx:.1f}" y="{yp-2.5:.1f}" font-family="DejaVu Sans, sans-serif" font-size="6.3" font-weight="bold" fill="{col}" text-anchor="middle">{rv:.0f}</text>')
        lines.append(f'<text x="{cx:.1f}" y="{ay1+11}" font-family="DejaVu Sans, sans-serif" font-size="6.3" fill="#1e293b" text-anchor="middle">{lbl}</text>')
    lines.append(f'<text x="{(ax0+ax1)/2}" y="{ay1+24}" font-family="DejaVu Sans, sans-serif" font-size="7.2" fill="#1e293b" text-anchor="middle">Schur Power d -&gt; Mask M_R (== r_S, 0/80 err)</text>')

    # Panel B (center): ECDLP-IDEA-056 Block-Krylov Dimension Scaling vs L in {8..48}
    bx0, bx1, by0, by1 = 330, 575, 42, 242
    lines.append(f'<rect x="{bx0}" y="{by0}" width="{bx1-bx0}" height="{by1-by0}" fill="#ffffff" stroke="#cbd5e1" stroke-width="1"/>')
    lines.append(f'<text x="{(bx0+bx1)/2}" y="34" font-family="DejaVu Sans, sans-serif" font-size="8.4" font-weight="bold" fill="#1e3a8a" text-anchor="middle">B. IDEA-056 Krylov Dim vs Deck Size L (log-log)</text>')

    ls = [8, 12, 16, 24, 32, 48]
    krows = meas["part2_idea056_krylov"]["scaling_rows"]
    ell_dims = [sum(r["mean_elliptic_krylov_dim"] for r in krows if r["deck_l"] == l) / 2.0 for l in ls]
    plant_dims = [float(l) for l in ls]
    gate_dims = [8.0 * ((l / 8.0) ** 1.25) for l in ls]

    def map_bx(l_val: float) -> float:
        return bx0 + (math.log(l_val) - math.log(7.2)) / (math.log(53.0) - math.log(7.2)) * (bx1 - bx0)

    def map_by(dv: float) -> float:
        return by1 - (math.log10(max(dv, 5.0)) - math.log10(5.0)) / (math.log10(3000.0) - math.log10(5.0)) * (by1 - by0)

    for yv in [10, 30, 100, 300, 1000, 2256]:
        yp = map_by(yv)
        lines.append(f'<line x1="{bx0}" y1="{yp:.1f}" x2="{bx1}" y2="{yp:.1f}" stroke="#e2e8f0" stroke-width="0.6"/>')
        lines.append(f'<text x="{bx0-4}" y="{yp+2.5:.1f}" font-family="DejaVu Sans, sans-serif" font-size="6.5" fill="#475569" text-anchor="end">{yv}</text>')
    for lv in ls:
        xp = map_bx(lv)
        lines.append(f'<line x1="{xp:.1f}" y1="{by0}" x2="{xp:.1f}" y2="{by1}" stroke="#f1f5f9" stroke-width="0.6"/>')
        lines.append(f'<text x="{xp:.1f}" y="{by1+11}" font-family="DejaVu Sans, sans-serif" font-size="6.6" fill="#475569" text-anchor="middle">{lv}</text>')
    lines.append(f'<text x="{(bx0+bx1)/2}" y="{by1+24}" font-family="DejaVu Sans, sans-serif" font-size="7.2" fill="#1e293b" text-anchor="middle">Subgroup-x Deck Size L (24 Ordinary Curves)</text>')

    for idx_s, (vals, col, dash, lbl) in enumerate([
        (ell_dims, "#dc2626", "", "Elliptic 2-Trans (alpha=2.03 >= 2.0)"),
        (gate_dims, "#d97706", "4,2", "IDEA-056 Gate (alpha <= 1.25)"),
        (plant_dims, "#16a34a", "", "Planted Control (alpha=1.00)"),
    ]):
        pts = " ".join(f"{map_bx(l):.1f},{map_by(v):.1f}" for l, v in zip(ls, vals))
        da = f' stroke-dasharray="{dash}"' if dash else ""
        lines.append(f'<polyline fill="none" stroke="{col}" stroke-width="1.8"{da} points="{pts}"/>')
        for l, v in zip(ls, vals):
            lines.append(f'<circle cx="{map_bx(l):.1f}" cy="{map_by(v):.1f}" r="2.2" fill="{col}"/>')
        ly = by0 + 13 + idx_s * 11
        lines.append(f'<rect x="{bx0+5}" y="{ly-7}" width="168" height="10" fill="#ffffff" fill-opacity="0.88"/>')
        lines.append(f'<line x1="{bx0+7}" y1="{ly-2}" x2="{bx0+19}" y2="{ly-2}" stroke="{col}" stroke-width="1.8"{da}/>')
        lines.append(f'<text x="{bx0+22}" y="{ly+0.5}" font-family="DejaVu Sans, sans-serif" font-size="6.5" fill="#0f172a">{html.escape(lbl)}</text>')

    # Panel C (right): End-to-End Cold 16..22-Bit ECDLP Median ops30 (log10 scale, 512/512 verified)
    cx0, cx1, cy0, cy1 = 615, 856, 42, 242
    lines.append(f'<rect x="{cx0}" y="{cy0}" width="{cx1-cx0}" height="{cy1-cy0}" fill="#ffffff" stroke="#cbd5e1" stroke-width="1"/>')
    lines.append(f'<text x="{(cx0+cx1)/2}" y="34" font-family="DejaVu Sans, sans-serif" font-size="8.4" font-weight="bold" fill="#1e3a8a" text-anchor="middle">C. Cold 16..22b ECDLP Median ops30 (512/512)</text>')

    bits = [16, 18, 20, 22]
    pooled = {r["solver"]: r["median_ops30_16_to_22b"] for r in meas["part3_e2e_ecdlp"]["pooled_by_solver"]}

    def map_cx(b_val: float) -> float:
        return cx0 + (b_val - 15.5) / (22.5 - 15.5) * (cx1 - cx0)

    def map_cy(ov: float) -> float:
        return cy1 - (math.log10(ov) - 3.8) / (8.5 - 3.8) * (cy1 - cy0)

    for exp10, lbl10 in [(4, "10^4"), (5, "10^5"), (6, "10^6"), (7, "10^7"), (8, "10^8")]:
        yp = map_cy(10.0 ** exp10)
        lines.append(f'<line x1="{cx0}" y1="{yp:.1f}" x2="{cx1}" y2="{yp:.1f}" stroke="#e2e8f0" stroke-width="0.6"/>')
        lines.append(f'<text x="{cx0-4}" y="{yp+2.5:.1f}" font-family="DejaVu Sans, sans-serif" font-size="6.4" fill="#475569" text-anchor="end">{lbl10}</text>')
    for bv in bits:
        xp = map_cx(bv)
        lines.append(f'<line x1="{xp:.1f}" y1="{cy0}" x2="{xp:.1f}" y2="{cy1}" stroke="#f1f5f9" stroke-width="0.6"/>')
        lines.append(f'<text x="{xp:.1f}" y="{cy1+11}" font-family="DejaVu Sans, sans-serif" font-size="6.6" fill="#475569" text-anchor="middle">{bv}b</text>')
    lines.append(f'<text x="{(cx0+cx1)/2}" y="{cy1+24}" font-family="DejaVu Sans, sans-serif" font-size="7.2" fill="#1e293b" text-anchor="middle">Prime Bit-Length (32 Cold Targets/Rung)</text>')

    e2e_series = [
        ("krylov_two_trans_ic", "#b91c1c", "IDEA-056 Krylov (3538x rho @ 22b)"),
        ("p1553_det_bisect_ic", "#7c3aed", "P1553 Det+Bisect (197x rho @ 22b)"),
        ("m5_asym_3_2_mitm", "#2563eb", "m=5 (3+2) MITM (10.5x rho @ 22b)"),
        ("cyclefree_pollard_rho", "#15803d", "W=16 Pollard Rho (46.0k @ 22b)"),
    ]
    for idx_s, (key, col, lbl) in enumerate(e2e_series):
        vals = pooled[key]
        pts = " ".join(f"{map_cx(b):.1f},{map_cy(v):.1f}" for b, v in zip(bits, vals))
        lines.append(f'<polyline fill="none" stroke="{col}" stroke-width="1.8" points="{pts}"/>')
        for b, v in zip(bits, vals):
            lines.append(f'<circle cx="{map_cx(b):.1f}" cy="{map_cy(v):.1f}" r="2.3" fill="{col}"/>')
        ly = cy0 + 12 + idx_s * 10.5
        lines.append(f'<rect x="{cx0+5}" y="{ly-7}" width="166" height="9.8" fill="#ffffff" fill-opacity="0.88"/>')
        lines.append(f'<line x1="{cx0+7}" y1="{ly-2}" x2="{cx0+18}" y2="{ly-2}" stroke="{col}" stroke-width="1.8"/>')
        lines.append(f'<text x="{cx0+21}" y="{ly+0.5}" font-family="DejaVu Sans, sans-serif" font-size="6.3" fill="#0f172a">{html.escape(lbl)}</text>')

    lines.append(
        '<text x="435" y="282" font-family="DejaVu Sans, sans-serif" font-size="7.2" font-weight="bold" fill="#15803d" text-anchor="middle">'
        'Exactness Gates: 96,000/96,000 L(3O) biconditional (0 FP/FN) | Query2P1 kappa=2.73 vs NTT 0.00 | 687/687 Phase-1 Krylov lift | 44 Lean 4 thms (0 sorry)</text>'
    )
    lines.append("</svg>\n")
    SVG_PATH.write_text("\n".join(lines), encoding="utf-8")
    assert SVG_PATH.stat().st_size < 65536, f"REPORT.svg >= 64 KiB: {SVG_PATH.stat().st_size}"


def render_pdf() -> None:
    page_w, page_h = A4
    margin = 10.0 * mm
    content_w = page_w - 2 * margin

    pdfmetrics.registerFont(TTFont("DejaVu", "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf"))
    pdfmetrics.registerFontFamily(
        "DejaVu", normal="DejaVu", bold="DejaVu", italic="DejaVu", boldItalic="DejaVu"
    )
    styles = getSampleStyleSheet()
    base = ParagraphStyle(
        "Base", parent=styles["BodyText"], fontName="DejaVu", fontSize=6.4, leading=8.2,
        spaceAfter=2.0, textColor=colors.HexColor("#172033"),
    )
    h1 = ParagraphStyle(
        "H1", parent=base, fontName="DejaVu", fontSize=10.2, leading=12.6,
        spaceBefore=1, spaceAfter=3.0, keepWithNext=True, textColor=colors.HexColor("#0f172a"),
    )
    h2 = ParagraphStyle(
        "H2", parent=base, fontName="DejaVu", fontSize=8.4, leading=10.4,
        spaceBefore=4.0, spaceAfter=2.0, keepWithNext=True, textColor=colors.HexColor("#123d68"),
    )
    small = ParagraphStyle("Small", parent=base, fontSize=5.1, leading=6.4, spaceAfter=0.8)
    caption = ParagraphStyle(
        "Caption", parent=small, alignment=TA_CENTER, textColor=colors.HexColor("#475569"),
        spaceBefore=1.0, spaceAfter=2.5,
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
                        "Figure: P1553 B=14 Schur-Hadamard TT saturation (Panel A), IDEA-056 L^2 Block-Krylov scaling (Panel B), and 16..22-bit cold ECDLP ops30 vs W=16 Pollard rho (Panel C) [pcc:unverified].",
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
                col_widths = [content_w / ncols] * ncols
                if ncols == 10:
                    col_widths = [
                        content_w * 0.08, content_w * 0.06, content_w * 0.06, content_w * 0.09,
                        content_w * 0.09, content_w * 0.09, content_w * 0.10, content_w * 0.07,
                        content_w * 0.14, content_w * 0.22,
                    ]
                elif ncols == 7 and "Solver Arm" in md_lines[i - len(rows) - 1]:
                    col_widths = [
                        content_w * 0.22, content_w * 0.14, content_w * 0.14, content_w * 0.14,
                        content_w * 0.14, content_w * 0.14, content_w * 0.08,
                    ]
                tbl = Table(rows, colWidths=col_widths, repeatRows=1)
                tbl.setStyle(
                    TableStyle(
                        [
                            ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#e2e8f0")),
                            ("GRID", (0, 0), (-1, -1), 0.35, colors.HexColor("#cbd5e1")),
                            ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
                            ("LEFTPADDING", (0, 0), (-1, -1), 1.8),
                            ("RIGHTPADDING", (0, 0), (-1, -1), 1.8),
                            ("TOPPADDING", (0, 0), (-1, -1), 1.2),
                            ("BOTTOMPADDING", (0, 0), (-1, -1), 1.2),
                        ]
                    )
                )
                story.append(tbl)
                story.append(Spacer(1, 2.0))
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
