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
    p1 = meas["panel1_known_label_ladder"]
    p2 = meas["panel2_zaslavsky_pooled_families"]
    p3_perc = meas["panel3_2lp_percolation_vs_nulls"]

    w, h = 870, 315
    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">',
        '<rect width="100%" height="100%" fill="#f8fafc"/>',
        '<text x="435" y="19" font-family="DejaVu Sans, sans-serif" font-size="11.0" font-weight="bold" fill="#0f172a" text-anchor="middle">'
        'PRIME-SIGNED-GAIN-GRAPH-CONSTRUCTOR-20261223: Known-Label Constructors, Zaslavsky Cycle Balance &amp; 2LP Rewire Null</text>',
    ]

    # Panel A (Left): Panel 1 E2E ops30 across 12b..20b (log10 in [3.0, 8.0])
    ax0, ax1, ay0, ay1 = 44, 294, 45, 260
    lines.append(f'<rect x="{ax0}" y="{ay0}" width="{ax1-ax0}" height="{ay1-ay0}" fill="#ffffff" stroke="#cbd5e1" stroke-width="1"/>')
    lines.append(f'<text x="{(ax0+ax1)/2}" y="36" font-family="DejaVu Sans, sans-serif" font-size="8.6" font-weight="bold" fill="#1e3a8a" text-anchor="middle">A. Known-Label E2E ECDLP Cost (ops30, log10)</text>')

    bits_p1 = [12, 14, 16, 18, 20]

    def map_ax(b: int) -> float:
        return ax0 + 16 + ((b - 12) / 8.0) * (ax1 - ax0 - 32)

    def map_ay(val: float) -> float:
        lv = max(3.0, min(8.0, math.log10(max(val, 1000.0))))
        return ay1 - ((lv - 3.0) / 5.0) * (ay1 - ay0)

    for exp_v in range(3, 9):
        yp = map_ay(10 ** exp_v)
        lines.append(f'<line x1="{ax0}" y1="{yp:.1f}" x2="{ax1}" y2="{yp:.1f}" stroke="#e2e8f0" stroke-width="0.7"/>')
        lines.append(f'<text x="{ax0-4}" y="{yp+2.5:.1f}" font-family="DejaVu Sans, sans-serif" font-size="6.8" fill="#475569" text-anchor="end">10^{exp_v}</text>')
    for bv in bits_p1:
        xp = map_ax(bv)
        lines.append(f'<line x1="{xp:.1f}" y1="{ay0}" x2="{xp:.1f}" y2="{ay1}" stroke="#f1f5f9" stroke-width="0.7"/>')
        lines.append(f'<text x="{xp:.1f}" y="{ay1+12}" font-family="DejaVu Sans, sans-serif" font-size="7.0" fill="#475569" text-anchor="middle">{bv}b</text>')
    lines.append(f'<text x="{(ax0+ax1)/2}" y="{ay1+24}" font-family="DejaVu Sans, sans-serif" font-size="7.5" fill="#1e293b" text-anchor="middle">Prime Ladder (12b .. 20b)</text>')

    series_p1 = [
        ("poly_e2e_mean_ops30", "#b91c1c", "3,0", "poly_tree H(Z) (23.0M @ 20b)"),
        ("hash_e2e_mean_ops30", "#ea580c", "4,2", "hash_pair_dict (181k @ 20b)"),
        ("prony_e2e_mean_ops30", "#7c3aed", "3,0", "cubic_prony_4seed (161k @ 20b)"),
        ("bsgs_e2e_mean_ops30", "#2563eb", "4,2", "multitarget_bsgs (38.4k @ 20b)"),
        ("rho_e2e_mean_ops30", "#15803d", "3,0", "pollard_rho W=16 (22.2k @ 20b)"),
    ]
    for idx, (field, col, dash, lbl) in enumerate(series_p1):
        vals = []
        for bv in bits_p1:
            sub = [r[field] for r in p1 if r["bits"] == bv]
            vals.append(sum(sub) / len(sub))
        pts = " ".join(f"{map_ax(b):.1f},{map_ay(v):.1f}" for b, v in zip(bits_p1, vals))
        dash_attr = "" if dash == "3,0" else f' stroke-dasharray="{dash}"'
        lines.append(f'<polyline fill="none" stroke="{col}" stroke-width="1.8"{dash_attr} points="{pts}"/>')
        for b, v in zip(bits_p1, vals):
            lines.append(f'<circle cx="{map_ax(b):.1f}" cy="{map_ay(v):.1f}" r="2.2" fill="{col}"/>')
        ly = ay0 + 9 + idx * 10.5
        lines.append(f'<rect x="{ax0+5}" y="{ly-6}" width="154" height="9.5" fill="#ffffff" fill-opacity="0.86"/>')
        lines.append(f'<line x1="{ax0+8}" y1="{ly-1.5}" x2="{ax0+20}" y2="{ly-1.5}" stroke="{col}" stroke-width="1.8"{dash_attr}/>')
        lines.append(f'<text x="{ax0+24}" y="{ly+1}" font-family="DejaVu Sans, sans-serif" font-size="6.4" fill="#0f172a">{html.escape(lbl)}</text>')

    # Panel B (Center): Zaslavsky Gain Cycle Imbalance Rates (Diamond vs Relation) across 48 curves
    bx0, bx1, by0, by1 = 330, 580, 45, 260
    lines.append(f'<rect x="{bx0}" y="{by0}" width="{bx1-bx0}" height="{by1-by0}" fill="#ffffff" stroke="#cbd5e1" stroke-width="1"/>')
    lines.append(f'<text x="{(bx0+bx1)/2}" y="36" font-family="DejaVu Sans, sans-serif" font-size="8.6" font-weight="bold" fill="#1e3a8a" text-anchor="middle">B. Zaslavsky Cycle Imbalance Rate (48 Curves)</text>')

    def map_by(rate: float) -> float:
        return by1 - max(0.0, min(1.0, rate)) * (by1 - by0 - 16)

    for rv, lbl in [(0.0, "0%"), (0.25, "25%"), (0.50, "50%"), (0.75, "75%"), (1.0, "100%")]:
        yp = map_by(rv)
        lines.append(f'<line x1="{bx0}" y1="{yp:.1f}" x2="{bx1}" y2="{yp:.1f}" stroke="#e2e8f0" stroke-width="0.7"/>')
        lines.append(f'<text x="{bx0-4}" y="{yp+2.5:.1f}" font-family="DejaVu Sans, sans-serif" font-size="6.8" fill="#475569" text-anchor="end">{lbl}</text>')

    short_names = ["Scalar\nCtrl", "Chord\nSlope", "Miller\nRatio", "x(v-u)\nStep", "Semaev\nS_3", "PGL_2\nMobius"]
    cw = (bx1 - bx0) / len(p2)
    for idx, (fam, sname) in enumerate(zip(p2, short_names)):
        cx = bx0 + (idx + 0.5) * cw
        dr = fam["diamond_imbalance_rate"]
        rr = fam["relation_imbalance_rate"]
        yd = map_by(dr)
        yr = map_by(rr)
        dh = max(1.5, by1 - yd)
        rh = max(1.5, by1 - yr)
        dcol = "#15803d" if dr < 0.01 else "#2563eb"
        rcol = "#15803d" if rr < 0.01 else "#b91c1c"
        lines.append(f'<rect x="{cx-12:.1f}" y="{by1-dh:.1f}" width="10" height="{dh:.1f}" fill="{dcol}" opacity="0.86"/>')
        lines.append(f'<rect x="{cx+1:.1f}" y="{by1-rh:.1f}" width="10" height="{rh:.1f}" fill="{rcol}" opacity="0.90"/>')
        parts = sname.split("\n")
        lines.append(f'<text x="{cx:.1f}" y="{by1+11}" font-family="DejaVu Sans, sans-serif" font-size="6.3" fill="#1e293b" text-anchor="middle">{parts[0]}</text>')
        lines.append(f'<text x="{cx:.1f}" y="{by1+19}" font-family="DejaVu Sans, sans-serif" font-size="6.1" fill="#475569" text-anchor="middle">{parts[1]}</text>')

    lines.append(f'<rect x="{bx0+8}" y="{by0+5}" width="184" height="23" fill="#ffffff" fill-opacity="0.90" stroke="#e2e8f0" stroke-width="0.6"/>')
    lines.append(f'<rect x="{bx0+12}" y="{by0+9}" width="8" height="6" fill="#2563eb"/>')
    lines.append(f'<text x="{bx0+24}" y="{by0+14}" font-family="DejaVu Sans, sans-serif" font-size="6.4" fill="#0f172a">Commuting diamonds (x(v-u): 0%)</text>')
    lines.append(f'<rect x="{bx0+12}" y="{by0+18}" width="8" height="6" fill="#b91c1c"/>')
    lines.append(f'<text x="{bx0+24}" y="{by0+23}" font-family="DejaVu Sans, sans-serif" font-size="6.4" fill="#0f172a">Relation cycles (5/5 coord: 100%)</text>')

    # Panel C (Right): 2LP Percolation Cycle Yield Elliptic vs Configuration-Model Rewire Null (22b & 20b)
    cx0, cx1, cy0, cy1 = 616, 854, 45, 260
    lines.append(f'<rect x="{cx0}" y="{cy0}" width="{cx1-cx0}" height="{cy1-cy0}" fill="#ffffff" stroke="#cbd5e1" stroke-width="1"/>')
    lines.append(f'<text x="{(cx0+cx1)/2}" y="36" font-family="DejaVu Sans, sans-serif" font-size="8.6" font-weight="bold" fill="#1e3a8a" text-anchor="middle">C. 2LP Cycle Rank vs Rewire Null (delta)</text>')

    deltas = [0.20, 0.60, 1.10]

    def map_cx(d: float) -> float:
        return cx0 + 22 + ((d - 0.15) / 1.05) * (cx1 - cx0 - 40)

    def map_cy(cval: float) -> float:
        return cy1 - (min(115.0, max(0.0, cval)) / 115.0) * (cy1 - cy0 - 12)

    for cv in [0, 25, 50, 75, 100]:
        yp = map_cy(cv)
        lines.append(f'<line x1="{cx0}" y1="{yp:.1f}" x2="{cx1}" y2="{yp:.1f}" stroke="#e2e8f0" stroke-width="0.7"/>')
        lines.append(f'<text x="{cx0-4}" y="{yp+2.5:.1f}" font-family="DejaVu Sans, sans-serif" font-size="6.8" fill="#475569" text-anchor="end">{cv}</text>')

    # Vertical percolation threshold delta = 0.25 and natural stop delta_nat = 0.028
    x_thresh = map_cx(0.25)
    lines.append(f'<line x1="{x_thresh:.1f}" y1="{cy0}" x2="{x_thresh:.1f}" y2="{cy1}" stroke="#dc2626" stroke-width="1.1" stroke-dasharray="3,2"/>')
    lines.append(f'<text x="{x_thresh+3:.1f}" y="{cy0+38}" font-family="DejaVu Sans, sans-serif" font-size="6.2" fill="#dc2626">delta=1/4</text>')

    for dv in deltas:
        xp = map_cx(dv)
        lines.append(f'<text x="{xp:.1f}" y="{cy1+12}" font-family="DejaVu Sans, sans-serif" font-size="7.0" fill="#475569" text-anchor="middle">{dv:.2f}</text>')
    lines.append(f'<text x="{(cx0+cx1)/2}" y="{cy1+24}" font-family="DejaVu Sans, sans-serif" font-size="7.5" fill="#1e293b" text-anchor="middle">2LP Edge Density delta = |E_2LP| / |L|</text>')

    for idx_b, (bv, col_e, col_r) in enumerate([(22, "#0f172a", "#15803d"), (20, "#2563eb", "#ea580c")]):
        ell_pts, rew_pts = [], []
        for dv in deltas:
            sub = [r for r in p3_perc if r["bits"] == bv and abs(r["delta_target"] - dv) < 1e-6]
            ev = sum(r["ell_mean_cycle_rank"] for r in sub) / len(sub)
            rv = sum(r["rewire_mean_cycle_rank"] for r in sub) / len(sub)
            ell_pts.append((map_cx(dv), map_cy(ev)))
            rew_pts.append((map_cx(dv), map_cy(rv)))
        e_str = " ".join(f"{x:.1f},{y:.1f}" for x, y in ell_pts)
        r_str = " ".join(f"{x:.1f},{y:.1f}" for x, y in rew_pts)
        lines.append(f'<polyline fill="none" stroke="{col_e}" stroke-width="1.9" points="{e_str}"/>')
        lines.append(f'<polyline fill="none" stroke="{col_r}" stroke-width="1.7" stroke-dasharray="4,2" points="{r_str}"/>')
        for x, y in ell_pts:
            lines.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="2.5" fill="{col_e}"/>')
        ly = cy0 + 8 + idx_b * 21
        lines.append(f'<line x1="{cx0+8}" y1="{ly}" x2="{cx0+20}" y2="{ly}" stroke="{col_e}" stroke-width="1.9"/>')
        lines.append(f'<text x="{cx0+24}" y="{ly+2.3}" font-family="DejaVu Sans, sans-serif" font-size="6.3" fill="#0f172a">{bv}b Elliptic 2LP (z=+0.37 @ 0.60)</text>')
        lines.append(f'<line x1="{cx0+8}" y1="{ly+9.5}" x2="{cx0+20}" y2="{ly+9.5}" stroke="{col_r}" stroke-width="1.7" stroke-dasharray="4,2"/>')
        lines.append(f'<text x="{cx0+24}" y="{ly+11.8}" font-family="DejaVu Sans, sans-serif" font-size="6.3" fill="#475569">{bv}b Config-Model Rewire Null</text>')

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
        "Base", parent=styles["BodyText"], fontName="DejaVu", fontSize=6.7, leading=8.7,
        spaceAfter=2.1, textColor=colors.HexColor("#172033"),
    )
    h1 = ParagraphStyle(
        "H1", parent=base, fontName="DejaVu", fontSize=10.6, leading=13.0,
        spaceBefore=1, spaceAfter=3.2, keepWithNext=True, textColor=colors.HexColor("#0f172a"),
    )
    h2 = ParagraphStyle(
        "H2", parent=base, fontName="DejaVu", fontSize=8.6, leading=10.6,
        spaceBefore=4.0, spaceAfter=2.0, keepWithNext=True, textColor=colors.HexColor("#123d68"),
    )
    small = ParagraphStyle("Small", parent=base, fontSize=5.2, leading=6.6, spaceAfter=0.8)
    caption = ParagraphStyle(
        "Caption", parent=small, alignment=TA_CENTER, textColor=colors.HexColor("#475569"),
        spaceBefore=1.5, spaceAfter=2.8,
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
                        "Figure: Known-label thin-domain constructors vs BSGS and Pollard rho across 12b..20b (Panel A), Zaslavsky coordinate gain imbalance across 48 curves (Panel B), and 2LP cycle yield vs configuration-model rewire null across 16b..22b (Panel C) [pcc:unverified].",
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
