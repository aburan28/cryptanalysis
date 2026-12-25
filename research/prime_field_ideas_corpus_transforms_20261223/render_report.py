#!/usr/bin/env python3
"""Generate 4-panel REPORT.svg and render REPORT.md + REPORT.svg into REPORT.pdf (< 64 KiB each)."""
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
    w, h = 860, 330
    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">',
        '<rect width="100%" height="100%" fill="#f8fafc"/>',
        '<text x="430" y="18" font-family="DejaVu Sans, sans-serif" font-size="11.0" font-weight="bold" fill="#0f172a" text-anchor="middle">'
        'IDEAS-CORPUS-TRANSFORMS-20261223: 4-Panel Spinor-Matchgate, Elliptic-Net, Cremona-Toric &amp; Isogeny-Class Audit</text>',
    ]

    # Panel A (top-left): Spinor-Matchgate Pass Rate (%) & Balanced Width Scaling (11..18b)
    ax0, ax1, ay0, ay1 = 44, 412, 38, 162
    lines.append(f'<rect x="{ax0}" y="{ay0}" width="{ax1-ax0}" height="{ay1-ay0}" fill="#ffffff" stroke="#cbd5e1" stroke-width="1"/>')
    lines.append(f'<text x="{(ax0+ax1)/2}" y="31" font-family="DejaVu Sans, sans-serif" font-size="8.6" font-weight="bold" fill="#1e3a8a" text-anchor="middle">A. IDEA-050 Spinor-Matchgate Orbit (96 Curves, 11..18b) &amp; Width W(N)</text>')

    pa_rows = meas["panel_a_idea_050"]["rung_rows"]
    bits_a = [11, 12, 13, 14, 15, 16, 17, 18]
    w_means = []
    for b in bits_a:
        sub = [r["mean_balanced_relation_rank"] for r in pa_rows if r["bits"] == b]
        w_means.append(sum(sub) / len(sub))

    def map_ax(b: float) -> float:
        return ax0 + 18 + (b - 11.0) / 7.0 * (ax1 - ax0 - 150)

    def map_ay(wv: float) -> float:
        return ay1 - 16 - ((wv - 8.0) / 52.0) * (ay1 - ay0 - 28)

    for yv in [10, 25, 40, 55]:
        yp = map_ay(yv)
        lines.append(f'<line x1="{ax0+14}" y1="{yp:.1f}" x2="{ax1-126}" y2="{yp:.1f}" stroke="#e2e8f0" stroke-width="0.7"/>')
        lines.append(f'<text x="{ax0+11}" y="{yp+2.5:.1f}" font-family="DejaVu Sans, sans-serif" font-size="6.8" fill="#475569" text-anchor="end">{yv}</text>')

    pts_a = " ".join(f"{map_ax(b):.1f},{map_ay(v):.1f}" for b, v in zip(bits_a, w_means))
    lines.append(f'<polyline fill="none" stroke="#2563eb" stroke-width="1.8" points="{pts_a}"/>')
    for b, v in zip(bits_a, w_means):
        xp, yp = map_ax(b), map_ay(v)
        lines.append(f'<circle cx="{xp:.1f}" cy="{yp:.1f}" r="2.2" fill="#2563eb"/>')
        if b in (11, 13, 15, 17, 18):
            lines.append(f'<text x="{xp:.1f}" y="{ay1-5}" font-family="DejaVu Sans, sans-serif" font-size="6.5" fill="#475569" text-anchor="middle">{b}b</text>')

    # Mini bar inset inside Panel A right side: Planted 100% vs Elliptic 0%
    bx_base = ax1 - 112
    lines.append(f'<rect x="{bx_base}" y="{ay0+10}" width="104" height="{ay1-ay0-20}" rx="3" fill="#f8fafc" stroke="#cbd5e1" stroke-width="0.7"/>')
    lines.append(f'<text x="{bx_base+52}" y="{ay0+21}" font-family="DejaVu Sans, sans-serif" font-size="6.8" font-weight="bold" fill="#0f172a" text-anchor="middle">GL2^4 Orbit Pass</text>')
    lines.append(f'<rect x="{bx_base+14}" y="{ay0+30}" width="24" height="62" fill="#16a34a"/>')
    lines.append(f'<text x="{bx_base+26}" y="{ay0+28}" font-family="DejaVu Sans, sans-serif" font-size="6.6" font-weight="bold" fill="#15803d" text-anchor="middle">100%</text>')
    lines.append(f'<text x="{bx_base+26}" y="{ay0+101}" font-family="DejaVu Sans, sans-serif" font-size="6.3" fill="#334155" text-anchor="middle">Planted</text>')
    lines.append(f'<rect x="{bx_base+64}" y="{ay0+90}" width="24" height="2" fill="#dc2626"/>')
    lines.append(f'<text x="{bx_base+76}" y="{ay0+86}" font-family="DejaVu Sans, sans-serif" font-size="6.6" font-weight="bold" fill="#dc2626" text-anchor="middle">0.0%</text>')
    lines.append(f'<text x="{bx_base+76}" y="{ay0+101}" font-family="DejaVu Sans, sans-serif" font-size="6.3" fill="#334155" text-anchor="middle">Elliptic</text>')
    lines.append(f'<text x="{ax0+22}" y="{ay0+16}" font-family="DejaVu Sans, sans-serif" font-size="6.8" fill="#1d4ed8">Width W ~ N^0.334 (R^2=1.00)</text>')
    lines.append(f'<text x="{ax0+22}" y="{ay0+26}" font-family="DejaVu Sans, sans-serif" font-size="6.6" fill="#dc2626">GL2(F_5)^4: 0 / 810,000 bases</text>')

    # Panel B (top-right): Elliptic-Net Minimal Annihilator Order log2(r*) vs Bit Rung (10..16b)
    bx0, bx1, by0, by1 = 456, 836, 38, 162
    lines.append(f'<rect x="{bx0}" y="{by0}" width="{bx1-bx0}" height="{by1-by0}" fill="#ffffff" stroke="#cbd5e1" stroke-width="1"/>')
    lines.append(f'<text x="{(bx0+bx1)/2}" y="31" font-family="DejaVu Sans, sans-serif" font-size="8.6" font-weight="bold" fill="#1e3a8a" text-anchor="middle">B. IDEA-006 Elliptic-Net Minimal Annihilator log2(r*) vs N (10..16b)</text>')

    pb_rows = meas["panel_b_idea_006"]["rung_rows"]
    bits_b = [10, 11, 12, 13, 14, 15, 16]
    lr_net, lr_pl = [], []
    for b in bits_b:
        sub = [r for r in pb_rows if r["bits"] == b]
        lr_net.append(math.log2(sum(r["mean_net_ratio_r_star"] for r in sub) / len(sub)))
        lr_pl.append(math.log2(4.0))

    def map_bx(b: float) -> float:
        return bx0 + 28 + (b - 10.0) / 6.0 * (bx1 - bx0 - 46)

    def map_by(lv: float) -> float:
        return by1 - 16 - ((lv - 1.5) / 15.0) * (by1 - by0 - 26)

    for yv in [2, 6, 10, 14]:
        yp = map_by(yv)
        lines.append(f'<line x1="{bx0+24}" y1="{yp:.1f}" x2="{bx1-12}" y2="{yp:.1f}" stroke="#e2e8f0" stroke-width="0.7"/>')
        lines.append(f'<text x="{bx0+20}" y="{yp+2.5:.1f}" font-family="DejaVu Sans, sans-serif" font-size="6.8" fill="#475569" text-anchor="end">2^{yv}</text>')

    pts_bn = " ".join(f"{map_bx(b):.1f},{map_by(v):.1f}" for b, v in zip(bits_b, lr_net))
    pts_bp = " ".join(f"{map_bx(b):.1f},{map_by(v):.1f}" for b, v in zip(bits_b, lr_pl))
    lines.append(f'<polyline fill="none" stroke="#dc2626" stroke-width="1.9" points="{pts_bn}"/>')
    lines.append(f'<polyline fill="none" stroke="#16a34a" stroke-width="1.8" stroke-dasharray="4,2" points="{pts_bp}"/>')
    for b, vn, vp in zip(bits_b, lr_net, lr_pl):
        lines.append(f'<circle cx="{map_bx(b):.1f}" cy="{map_by(vn):.1f}" r="2.2" fill="#dc2626"/>')
        lines.append(f'<circle cx="{map_bx(b):.1f}" cy="{map_by(vp):.1f}" r="2.0" fill="#16a34a"/>')
        lines.append(f'<text x="{map_bx(b):.1f}" y="{by1-5}" font-family="DejaVu Sans, sans-serif" font-size="6.6" fill="#475569" text-anchor="middle">{b}b</text>')
    lines.append(f'<text x="{bx0+32}" y="{by0+16}" font-family="DejaVu Sans, sans-serif" font-size="6.9" font-weight="bold" fill="#dc2626">Stange rank-2 net ratio: r*(N) = N (slope = 1.000 &gt;= 0.25 gate)</text>')
    lines.append(f'<text x="{bx0+32}" y="{by0+27}" font-family="DejaVu Sans, sans-serif" font-size="6.9" font-weight="bold" fill="#15803d">Planted r*=4 LRS control: slope = 0.000 (112/112 O(1) shift solves)</text>')

    # Panel C (bottom-left): Cremona Saturated Mixed Volume Ratio MV_sat / MV_orig
    cx0, cx1, cy0, cy1 = 44, 412, 192, 314
    lines.append(f'<rect x="{cx0}" y="{cy0}" width="{cx1-cx0}" height="{cy1-cy0}" fill="#ffffff" stroke="#cbd5e1" stroke-width="1"/>')
    lines.append(f'<text x="{(cx0+cx1)/2}" y="185" font-family="DejaVu Sans, sans-serif" font-size="8.6" font-weight="bold" fill="#1e3a8a" text-anchor="middle">C. IDEA-059 Saturated Mixed-Volume Ratio MV_sat / MV_orig (96 Curves)</text>')

    bars_c = [
        ("BKK 2D/3D (+Ctrl)", 0.50, "#16a34a"),
        ("S3 (1/u1,1/u2)", 1.00, "#64748b"),
        ("S4 3D (1/u_i)", 1.00, "#64748b"),
        ("S3 de Jonq.", 1.50, "#dc2626"),
        ("S4 3D de Jonq.", 1.6875, "#dc2626"),
        ("S3_sym de Jonq.", 2.00, "#b91c1c"),
    ]
    def map_cy(rv: float) -> float:
        return cy1 - 18 - (rv / 2.25) * (cy1 - cy0 - 28)

    y_one = map_cy(1.0)
    lines.append(f'<line x1="{cx0+22}" y1="{y_one:.1f}" x2="{cx1-8}" y2="{y_one:.1f}" stroke="#0f172a" stroke-width="1.0" stroke-dasharray="3,2"/>')
    lines.append(f'<text x="{cx0+20}" y="{y_one+2.5:.1f}" font-family="DejaVu Sans, sans-serif" font-size="6.7" fill="#0f172a" text-anchor="end">1.0x</text>')
    slot_c = (cx1 - cx0 - 34) / len(bars_c)
    base_y = cy1 - 18
    for idx, (lbl, rv, col) in enumerate(bars_c):
        xc = cx0 + 26 + (idx + 0.5) * slot_c
        yt = map_cy(rv)
        lines.append(f'<rect x="{xc-14:.1f}" y="{yt:.1f}" width="28" height="{base_y-yt:.1f}" fill="{col}"/>')
        lines.append(f'<text x="{xc:.1f}" y="{yt-2.5:.1f}" font-family="DejaVu Sans, sans-serif" font-size="6.6" font-weight="bold" fill="{col}" text-anchor="middle">{rv:.2f}x</text>')
        lines.append(f'<text x="{xc:.1f}" y="{cy1-6}" font-family="DejaVu Sans, sans-serif" font-size="5.9" fill="#334155" text-anchor="middle">{html.escape(lbl)}</text>')
    lines.append(f'<text x="{cx0+28}" y="{cy0+14}" font-family="DejaVu Sans, sans-serif" font-size="6.8" fill="#0f172a">Open-torus witness loss: 0 / 96 curves (100% bijection) | Strict elliptic drops: 0 / 96</text>')

    # Panel D (bottom-right): Isogeny-Class Cold ECDLP Operations log10(ops) & Yield Spread Decay (12..18b)
    dx0, dx1, dy0, dy1 = 456, 836, 192, 314
    lines.append(f'<rect x="{dx0}" y="{dy0}" width="{dx1-dx0}" height="{dy1-dy0}" fill="#ffffff" stroke="#cbd5e1" stroke-width="1"/>')
    lines.append(f'<text x="{(dx0+dx1)/2}" y="185" font-family="DejaVu Sans, sans-serif" font-size="8.6" font-weight="bold" fill="#1e3a8a" text-anchor="middle">D. IDEA-434 Cold Velu-Class IC vs Single IC vs W=16 Pollard Rho (12..18b)</text>')

    pd_recs = meas["panel_d_idea_434"]["class_records"]
    bits_d = [12, 14, 16, 18]
    l_cold, l_sing, l_rho = [], [], []
    for b in bits_d:
        sub = [r for r in pd_recs if r["bits"] == b]
        l_cold.append(math.log10(sum(r["cold_velu_ic_ops"] for r in sub) / len(sub)))
        l_sing.append(math.log10(sum(r["single_curve_ic_ops"] for r in sub) / len(sub)))
        l_rho.append(math.log10(sum(r["pollard_rho_w16_ops"] for r in sub) / len(sub)))

    def map_dx(b: float) -> float:
        return dx0 + 32 + (b - 12.0) / 6.0 * (dx1 - dx0 - 52)

    def map_dy(lv: float) -> float:
        return dy1 - 18 - ((lv - 2.3) / 3.1) * (dy1 - dy0 - 28)

    for yv in [2.5, 3.5, 4.5, 5.2]:
        yp = map_dy(yv)
        lines.append(f'<line x1="{dx0+28}" y1="{yp:.1f}" x2="{dx1-12}" y2="{yp:.1f}" stroke="#e2e8f0" stroke-width="0.7"/>')
        lines.append(f'<text x="{dx0+25}" y="{yp+2.5:.1f}" font-family="DejaVu Sans, sans-serif" font-size="6.5" fill="#475569" text-anchor="end">10^{yv:.1f}</text>')

    for vals, col, dash in [(l_cold, "#dc2626", ""), (l_sing, "#7c3aed", ""), (l_rho, "#16a34a", ' stroke-dasharray="4,2"')]:
        pts_d = " ".join(f"{map_dx(b):.1f},{map_dy(v):.1f}" for b, v in zip(bits_d, vals))
        lines.append(f'<polyline fill="none" stroke="{col}" stroke-width="1.8"{dash} points="{pts_d}"/>')
        for b, v in zip(bits_d, vals):
            lines.append(f'<circle cx="{map_dx(b):.1f}" cy="{map_dy(v):.1f}" r="2.2" fill="{col}"/>')
    for b in bits_d:
        lines.append(f'<text x="{map_dx(b):.1f}" y="{dy1-6}" font-family="DejaVu Sans, sans-serif" font-size="6.6" fill="#475569" text-anchor="middle">{b}b</text>')

    lines.append(f'<text x="{dx0+34}" y="{dy0+13}" font-family="DejaVu Sans, sans-serif" font-size="6.6" font-weight="bold" fill="#dc2626">Cold Velu-enum + Best-Curve IC (135.3x &gt; rho @ 18b) | Spread slope = -0.194 (~ -1/6)</text>')
    lines.append(f'<text x="{dx0+34}" y="{dy0+23}" font-family="DejaVu Sans, sans-serif" font-size="6.6" fill="#7c3aed">Single-Curve m=3 IC (44.5x &gt; rho @ 18b)</text>')
    lines.append(f'<text x="{dx0+210}" y="{dy0+23}" font-family="DejaVu Sans, sans-serif" font-size="6.6" font-weight="bold" fill="#15803d">W=16 Pollard Rho (48/48 = 100% solves)</text>')

    lines.append("</svg>\n")
    SVG_PATH.write_text("\n".join(lines), encoding="utf-8")
    assert SVG_PATH.stat().st_size < 65536, f"REPORT.svg >= 64 KiB: {SVG_PATH.stat().st_size}"


def render_pdf() -> None:
    page_w, page_h = A4
    margin = 10.5 * mm
    content_w = page_w - 2 * margin

    pdfmetrics.registerFont(TTFont("DejaVu", "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf"))
    pdfmetrics.registerFontFamily(
        "DejaVu", normal="DejaVu", bold="DejaVu", italic="DejaVu", boldItalic="DejaVu"
    )
    styles = getSampleStyleSheet()
    base = ParagraphStyle(
        "Base", parent=styles["BodyText"], fontName="DejaVu", fontSize=6.7, leading=8.6,
        spaceAfter=2.2, textColor=colors.HexColor("#172033"),
    )
    h1 = ParagraphStyle(
        "H1", parent=base, fontName="DejaVu", fontSize=10.5, leading=13.0,
        spaceBefore=1, spaceAfter=3.2, keepWithNext=True, textColor=colors.HexColor("#0f172a"),
    )
    h2 = ParagraphStyle(
        "H2", parent=base, fontName="DejaVu", fontSize=8.6, leading=10.6,
        spaceBefore=4.0, spaceAfter=2.0, keepWithNext=True, textColor=colors.HexColor("#123d68"),
    )
    small = ParagraphStyle("Small", parent=base, fontSize=5.3, leading=6.7, spaceAfter=1.0)
    caption = ParagraphStyle(
        "Caption", parent=small, alignment=TA_CENTER, textColor=colors.HexColor("#475569"),
        spaceBefore=1.2, spaceAfter=2.8,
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
                        "Figure: Four-panel empirical audit across ECDLP-IDEA-050 (Panel A), ECDLP-IDEA-006 (Panel B), ECDLP-IDEA-059 (Panel C), and ECDLP-IDEA-434 (Panel D) [pcc:unverified].",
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
                if ncols == 6:
                    col_widths = [
                        content_w * 0.17,
                        content_w * 0.16,
                        content_w * 0.17,
                        content_w * 0.19,
                        content_w * 0.17,
                        content_w * 0.14,
                    ]
                elif ncols == 4:
                    col_widths = [
                        content_w * 0.08,
                        content_w * 0.30,
                        content_w * 0.32,
                        content_w * 0.30,
                    ]
                tbl = Table(rows, colWidths=col_widths, repeatRows=1)
                tbl.setStyle(
                    TableStyle(
                        [
                            ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#e2e8f0")),
                            ("GRID", (0, 0), (-1, -1), 0.35, colors.HexColor("#cbd5e1")),
                            ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
                            ("LEFTPADDING", (0, 0), (-1, -1), 2.0),
                            ("RIGHTPADDING", (0, 0), (-1, -1), 2.0),
                            ("TOPPADDING", (0, 0), (-1, -1), 1.3),
                            ("BOTTOMPADDING", (0, 0), (-1, -1), 1.3),
                        ]
                    )
                )
                story.append(tbl)
                story.append(Spacer(1, 2.2))
        elif line.startswith(("1. ", "2. ", "3. ", "4. ")):
            story.append(Paragraph(fmt_inline(line), base))
            i += 1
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
