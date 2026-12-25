#!/usr/bin/env python3
"""Generate 4-module REPORT.svg and render REPORT.md + REPORT.svg into REPORT.pdf (< 64 KiB each)."""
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
    w, h = 860, 336
    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">',
        '<rect width="100%" height="100%" fill="#f8fafc"/>',
        '<text x="430" y="18" font-family="DejaVu Sans, sans-serif" font-size="10.8" font-weight="bold" fill="#0f172a" text-anchor="middle">'
        'CORPUS-FINAL5-SCALAR-SUNIT-20261223: 4-Module Audit of Final 5 Active Ideas-Corpus Rows (IDEA-003, 008, 007, 009, 011)</text>',
    ]

    # Panel A (top-left): Module 1 (IDEA-003 & IDEA-008) — Cheon O(N^{1/4}) vs Rho vs Correspondence kappa+delta & Decay Delta_t
    ax0, ax1, ay0, ay1 = 44, 412, 38, 164
    lines.append(f'<rect x="{ax0}" y="{ay0}" width="{ax1-ax0}" height="{ay1-ay0}" fill="#ffffff" stroke="#cbd5e1" stroke-width="1"/>')
    lines.append(f'<text x="{(ax0+ax1)/2}" y="31" font-family="DejaVu Sans, sans-serif" font-size="8.4" font-weight="bold" fill="#1e3a8a" text-anchor="middle">M1. IDEA-003 &amp; 008: Cheon O(N^0.25) vs Rho &amp; Corr. kappa+delta (10..18b)</text>')

    m1_rows = meas["module_1_idea_003_008"]["rung_rows"]
    bits_1 = [10, 12, 14, 16, 18]
    l_cheon, l_rho, bq_kd = [], [], []
    for b in bits_1:
        sub = [r for r in m1_rows if r["bits"] == b]
        l_cheon.append(math.log10(sum(r["mean_cheon_ops"] for r in sub) / len(sub)))
        l_rho.append(math.log10(sum(r["mean_rho_ops"] for r in sub) / len(sub)))
        bq_kd.append(min(r["biquad_kappa_plus_delta"] for r in sub))

    def map_ax(b: float) -> float:
        return ax0 + 26 + (b - 10.0) / 8.0 * (ax1 - ax0 - 148)

    def map_ay(lv: float) -> float:
        return ay1 - 16 - ((lv - 1.8) / 1.9) * (ay1 - ay0 - 28)

    for yv in [2.0, 2.5, 3.0, 3.5]:
        yp = map_ay(yv)
        lines.append(f'<line x1="{ax0+22}" y1="{yp:.1f}" x2="{ax1-118}" y2="{yp:.1f}" stroke="#e2e8f0" stroke-width="0.7"/>')
        lines.append(f'<text x="{ax0+19}" y="{yp+2.5:.1f}" font-family="DejaVu Sans, sans-serif" font-size="6.4" fill="#475569" text-anchor="end">10^{yv:.1f}</text>')

    pts_c = " ".join(f"{map_ax(b):.1f},{map_ay(v):.1f}" for b, v in zip(bits_1, l_cheon))
    pts_r = " ".join(f"{map_ax(b):.1f},{map_ay(v):.1f}" for b, v in zip(bits_1, l_rho))
    lines.append(f'<polyline fill="none" stroke="#16a34a" stroke-width="1.9" points="{pts_c}"/>')
    lines.append(f'<polyline fill="none" stroke="#2563eb" stroke-width="1.8" stroke-dasharray="4,2" points="{pts_r}"/>')
    for b, vc, vr in zip(bits_1, l_cheon, l_rho):
        lines.append(f'<circle cx="{map_ax(b):.1f}" cy="{map_ay(vc):.1f}" r="2.2" fill="#16a34a"/>')
        lines.append(f'<circle cx="{map_ax(b):.1f}" cy="{map_ay(vr):.1f}" r="2.2" fill="#2563eb"/>')
        lines.append(f'<text x="{map_ax(b):.1f}" y="{ay1-5}" font-family="DejaVu Sans, sans-serif" font-size="6.4" fill="#475569" text-anchor="middle">{b}b</text>')

    # Inset box inside M1 showing IDEA-003/008 obstruction bars
    ibx = ax1 - 110
    lines.append(f'<rect x="{ibx}" y="{ay0+8}" width="102" height="{ay1-ay0-16}" rx="3" fill="#f8fafc" stroke="#cbd5e1" stroke-width="0.7"/>')
    lines.append(f'<text x="{ibx+51}" y="{ay0+19}" font-family="DejaVu Sans, sans-serif" font-size="6.5" font-weight="bold" fill="#0f172a" text-anchor="middle">Exponents vs 0.50</text>')
    bar_m1 = [("Cheon", 0.24, "#16a34a"), ("Decay", 0.58, "#f59e0b"), ("Biquad", 1.03, "#dc2626")]
    for idx, (lbl, val, col) in enumerate(bar_m1):
        bx = ibx + 12 + idx * 30
        bh = min(val / 1.15, 1.0) * 60.0
        by = ay1 - 24 - bh
        lines.append(f'<rect x="{bx}" y="{by:.1f}" width="18" height="{bh:.1f}" fill="{col}"/>')
        lines.append(f'<text x="{bx+9}" y="{by-2:.1f}" font-family="DejaVu Sans, sans-serif" font-size="6.0" font-weight="bold" fill="{col}" text-anchor="middle">{val:.2f}</text>')
        lines.append(f'<text x="{bx+9}" y="{ay1-14}" font-family="DejaVu Sans, sans-serif" font-size="5.6" fill="#334155" text-anchor="middle">{lbl}</text>')
    y05 = ay1 - 24 - (0.50 / 1.15) * 60.0
    lines.append(f'<line x1="{ibx+6}" y1="{y05:.1f}" x2="{ibx+96}" y2="{y05:.1f}" stroke="#0f172a" stroke-width="0.8" stroke-dasharray="2,2"/>')
    lines.append(f'<text x="{ax0+26}" y="{ay0+14}" font-family="DejaVu Sans, sans-serif" font-size="6.5" font-weight="bold" fill="#15803d">Oracle Cheon (5.84x &lt; rho @ 18b)</text>')
    lines.append(f'<text x="{ax0+26}" y="{ay0+24}" font-family="DejaVu Sans, sans-serif" font-size="6.3" fill="#dc2626">Ord Weil e_N=1: 80/80 | SS ctrl: 20/20</text>')

    # Panel B (top-right): Module 2 (IDEA-007) — Cold Miller S-Unit Descent vs Bare MITM vs W=16 Pollard Rho
    bx0, bx1, by0, by1 = 456, 836, 38, 164
    lines.append(f'<rect x="{bx0}" y="{by0}" width="{bx1-bx0}" height="{by1-by0}" fill="#ffffff" stroke="#cbd5e1" stroke-width="1"/>')
    lines.append(f'<text x="{(bx0+bx1)/2}" y="31" font-family="DejaVu Sans, sans-serif" font-size="8.4" font-weight="bold" fill="#1e3a8a" text-anchor="middle">M2. IDEA-007: Cold Miller S-Unit vs Bare m=3 MITM vs W=16 Rho (10..18b)</text>')

    m2_rows = meas["module_2_idea_007"]["rung_rows"]
    l_su, l_mi, l_r2 = [], [], []
    for b in bits_1:
        sub = [r for r in m2_rows if r["bits"] == b]
        l_su.append(math.log10(sum(r["mean_sunit_ops"] for r in sub) / len(sub)))
        l_mi.append(math.log10(sum(r["mean_bare_mitm_ops"] for r in sub) / len(sub)))
        l_r2.append(math.log10(sum(r["mean_rho_ops"] for r in sub) / len(sub)))

    def map_bx(b: float) -> float:
        return bx0 + 30 + (b - 10.0) / 8.0 * (bx1 - bx0 - 48)

    def map_by(lv: float) -> float:
        return by1 - 16 - ((lv - 2.0) / 3.1) * (by1 - by0 - 26)

    for yv in [2.2, 3.0, 3.8, 4.6]:
        yp = map_by(yv)
        lines.append(f'<line x1="{bx0+26}" y1="{yp:.1f}" x2="{bx1-12}" y2="{yp:.1f}" stroke="#e2e8f0" stroke-width="0.7"/>')
        lines.append(f'<text x="{bx0+23}" y="{yp+2.5:.1f}" font-family="DejaVu Sans, sans-serif" font-size="6.4" fill="#475569" text-anchor="end">10^{yv:.1f}</text>')

    for vals, col, dash in [(l_su, "#dc2626", ""), (l_mi, "#7c3aed", ""), (l_r2, "#16a34a", ' stroke-dasharray="4,2"')]:
        pts = " ".join(f"{map_bx(b):.1f},{map_by(v):.1f}" for b, v in zip(bits_1, vals))
        lines.append(f'<polyline fill="none" stroke="{col}" stroke-width="1.8"{dash} points="{pts}"/>')
        for b, v in zip(bits_1, vals):
            lines.append(f'<circle cx="{map_bx(b):.1f}" cy="{map_by(v):.1f}" r="2.2" fill="{col}"/>')
    for b in bits_1:
        lines.append(f'<text x="{map_bx(b):.1f}" y="{by1-5}" font-family="DejaVu Sans, sans-serif" font-size="6.4" fill="#475569" text-anchor="middle">{b}b</text>')
    lines.append(f'<text x="{bx0+32}" y="{by0+14}" font-family="DejaVu Sans, sans-serif" font-size="6.6" font-weight="bold" fill="#dc2626">Miller S-Unit SLP: lambda=0.622 (22.4x &gt; rho @ 18b) | 0 shortcuts</text>')
    lines.append(f'<text x="{bx0+32}" y="{by0+24}" font-family="DejaVu Sans, sans-serif" font-size="6.4" fill="#7c3aed">Bare m=3 MITM (0.664) | Planted 180/180 acc, Corrupt 180/180 rej</text>')
    lines.append(f'<text x="{bx0+32}" y="{by0+34}" font-family="DejaVu Sans, sans-serif" font-size="6.4" font-weight="bold" fill="#15803d">W=16 Pollard Rho (slope=0.527, 180/180 verified cold solves)</text>')

    # Panel C (bottom-left): Module 3 (IDEA-009) — Trace-Zero Exclusion & Commutative End(E) vs Controls
    cx0, cx1, cy0, cy1 = 44, 412, 196, 320
    lines.append(f'<rect x="{cx0}" y="{cy0}" width="{cx1-cx0}" height="{cy1-cy0}" fill="#ffffff" stroke="#cbd5e1" stroke-width="1"/>')
    lines.append(f'<text x="{(cx0+cx1)/2}" y="189" font-family="DejaVu Sans, sans-serif" font-size="8.4" font-weight="bold" fill="#1e3a8a" text-anchor="middle">M3. IDEA-009: Trace-Zero Transfer Rate (%) — Ordinary vs Controls</text>')

    bars_c = [
        ("SS k=2 Dist.", 100.0, "#16a34a"),
        ("MNT k=3 Oracle", 100.0, "#16a34a"),
        ("Ord Incl. Tr=0", 0.0, "#dc2626"),
        ("Ord Comm. End", 0.0, "#dc2626"),
        ("MNT Pub. End", 0.0, "#dc2626"),
    ]
    def map_cy(pct: float) -> float:
        return cy1 - 20 - (pct / 115.0) * (cy1 - cy0 - 30)

    base_yc = cy1 - 20
    slot_c = (cx1 - cx0 - 28) / len(bars_c)
    for idx, (lbl, pct, col) in enumerate(bars_c):
        xc = cx0 + 18 + (idx + 0.5) * slot_c
        yt = map_cy(pct)
        bh = max(base_yc - yt, 2.0)
        lines.append(f'<rect x="{xc-16:.1f}" y="{base_yc-bh:.1f}" width="32" height="{bh:.1f}" fill="{col}"/>')
        lines.append(f'<text x="{xc:.1f}" y="{base_yc-bh-2.5:.1f}" font-family="DejaVu Sans, sans-serif" font-size="6.5" font-weight="bold" fill="{col}" text-anchor="middle">{pct:.0f}%</text>')
        lines.append(f'<text x="{xc:.1f}" y="{cy1-7}" font-family="DejaVu Sans, sans-serif" font-size="5.8" fill="#334155" text-anchor="middle">{html.escape(lbl)}</text>')
    lines.append(f'<text x="{cx0+16}" y="{cy0+13}" font-family="DejaVu Sans, sans-serif" font-size="6.5" fill="#0f172a">144 ord (E,k) pairs (k in 2,3,5): 1,440/1,440 Tr_k(i(R))=[k]R!=O | pi*psi=psi*pi =&gt; 0 transfers</text>')

    # Panel D (bottom-right): Module 4 (IDEA-011) — Elliptic Period Omega(N) vs W=16 Rho vs F_N^* Multiplicative Control
    dx0, dx1, dy0, dy1 = 456, 836, 196, 320
    lines.append(f'<rect x="{dx0}" y="{dy0}" width="{dx1-dx0}" height="{dy1-dy0}" fill="#ffffff" stroke="#cbd5e1" stroke-width="1"/>')
    lines.append(f'<text x="{(dx0+dx1)/2}" y="189" font-family="DejaVu Sans, sans-serif" font-size="8.4" font-weight="bold" fill="#1e3a8a" text-anchor="middle">M4. IDEA-011: Elliptic Period Omega(N) vs Rho vs F_N^* Control (10..18b)</text>')

    m4_rows = meas["module_4_idea_011"]["rung_rows"]
    l_per, l_r4, l_fp = [], [], []
    for b in bits_1:
        sub = [r for r in m4_rows if r["bits"] == b]
        l_per.append(math.log10(sum(r["mean_period_ec_ops"] for r in sub) / len(sub)))
        l_r4.append(math.log10(sum(r["mean_rho_ops"] for r in sub) / len(sub)))
        l_fp.append(math.log10(sum(r["mean_fp_star_ops"] for r in sub) / len(sub)))

    def map_dx(b: float) -> float:
        return dx0 + 30 + (b - 10.0) / 8.0 * (dx1 - dx0 - 48)

    def map_dy(lv: float) -> float:
        return dy1 - 18 - ((lv - 1.9) / 4.2) * (dy1 - dy0 - 28)

    for yv in [2.0, 3.0, 4.0, 5.0, 5.8]:
        yp = map_dy(yv)
        lines.append(f'<line x1="{dx0+26}" y1="{yp:.1f}" x2="{dx1-12}" y2="{yp:.1f}" stroke="#e2e8f0" stroke-width="0.7"/>')
        lines.append(f'<text x="{dx0+23}" y="{yp+2.5:.1f}" font-family="DejaVu Sans, sans-serif" font-size="6.4" fill="#475569" text-anchor="end">10^{yv:.1f}</text>')

    for vals, col, dash in [(l_per, "#dc2626", ""), (l_r4, "#2563eb", ' stroke-dasharray="4,2"'), (l_fp, "#16a34a", "")]:
        pts = " ".join(f"{map_dx(b):.1f},{map_dy(v):.1f}" for b, v in zip(bits_1, vals))
        lines.append(f'<polyline fill="none" stroke="{col}" stroke-width="1.8"{dash} points="{pts}"/>')
        for b, v in zip(bits_1, vals):
            lines.append(f'<circle cx="{map_dx(b):.1f}" cy="{map_dy(v):.1f}" r="2.2" fill="{col}"/>')
    for b in bits_1:
        lines.append(f'<text x="{map_dx(b):.1f}" y="{dy1-6}" font-family="DejaVu Sans, sans-serif" font-size="6.4" fill="#475569" text-anchor="middle">{b}b</text>')
    lines.append(f'<text x="{dx0+32}" y="{dy0+13}" font-family="DejaVu Sans, sans-serif" font-size="6.5" font-weight="bold" fill="#dc2626">Elliptic Period I_H: slope=1.031 (199.8x &gt; rho @ 18b, 60/60 solves)</text>')
    lines.append(f'<text x="{dx0+32}" y="{dy0+23}" font-family="DejaVu Sans, sans-serif" font-size="6.4" fill="#2563eb">W=16 Pollard Rho (60/60)</text>')
    lines.append(f'<text x="{dx0+168}" y="{dy0+23}" font-family="DejaVu Sans, sans-serif" font-size="6.4" font-weight="bold" fill="#15803d">F_N^* Control: slope=0.194 (60/60)</text>')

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
        "Base", parent=styles["BodyText"], fontName="DejaVu", fontSize=6.6, leading=8.4,
        spaceAfter=2.1, textColor=colors.HexColor("#172033"),
    )
    h1 = ParagraphStyle(
        "H1", parent=base, fontName="DejaVu", fontSize=10.2, leading=12.6,
        spaceBefore=1, spaceAfter=3.0, keepWithNext=True, textColor=colors.HexColor("#0f172a"),
    )
    h2 = ParagraphStyle(
        "H2", parent=base, fontName="DejaVu", fontSize=8.4, leading=10.2,
        spaceBefore=3.8, spaceAfter=1.8, keepWithNext=True, textColor=colors.HexColor("#123d68"),
    )
    small = ParagraphStyle("Small", parent=base, fontSize=5.2, leading=6.5, spaceAfter=1.0)
    caption = ParagraphStyle(
        "Caption", parent=small, alignment=TA_CENTER, textColor=colors.HexColor("#475569"),
        spaceBefore=1.2, spaceAfter=2.6,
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
                        "Figure: Four-module empirical audit covering ECDLP-IDEA-003 &amp; 008 (M1), ECDLP-IDEA-007 (M2), ECDLP-IDEA-009 (M3), and ECDLP-IDEA-011 (M4) [pcc:unverified].",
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
                        content_w * 0.16,
                        content_w * 0.17,
                        content_w * 0.17,
                        content_w * 0.19,
                        content_w * 0.18,
                        content_w * 0.13,
                    ]
                elif ncols == 5:
                    col_widths = [
                        content_w * 0.07,
                        content_w * 0.24,
                        content_w * 0.23,
                        content_w * 0.20,
                        content_w * 0.26,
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
        elif line.startswith(("1. ", "2. ", "3. ", "4. ", "5. ")):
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
