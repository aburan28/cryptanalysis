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
    w, h = 880, 320
    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">',
        '<rect width="100%" height="100%" fill="#f8fafc"/>',
        '<text x="440" y="19" font-family="DejaVu Sans, sans-serif" font-size="11.2" font-weight="bold" fill="#0f172a" text-anchor="middle">'
        'LANGE-WINTERHOF-INTERP-BOUND-20261223: Subset Degree Saturation, Degree-D Weil Ratios, &amp; Cold ops30 Scaling</text>',
    ]

    # ---------------- Panel A: Panel 1 Subset Degree Saturation (16b) ----------------
    ax0, ax1, ay0, ay1 = 46, 290, 44, 266
    lines.append(
        f'<rect x="{ax0}" y="{ay0}" width="{ax1 - ax0}" height="{ay1 - ay0}" fill="#ffffff" stroke="#cbd5e1" stroke-width="1"/>'
    )
    lines.append(
        f'<text x="{(ax0 + ax1) / 2}" y="36" font-family="DejaVu Sans, sans-serif" font-size="8.6" font-weight="bold" fill="#1e3a8a" text-anchor="middle">'
        'A. Panel 1: Exact Degree vs Subset Size (10..16b)</text>'
    )
    p1_rungs = [10, 12, 14, 16]
    p1_s0 = {r["bits"]: r for r in meas["panel1_rung_summary"] if r["omission"] == "s=0"}
    p1_s10 = {r["bits"]: r for r in meas["panel1_rung_summary"] if r["omission"] == "s=floor(M/10)"}

    def map_ax(b: float) -> float:
        return ax0 + (b - 10.0) / 6.0 * (ax1 - ax0)

    def map_ay(val: float) -> float:
        lv = math.log10(max(val, 2.0))
        return ay1 - ((lv - 0.3) / 4.4) * (ay1 - ay0)

    for exp_v, lbl in [(1, "10"), (2, "10^2"), (3, "10^3"), (4, "10^4")]:
        yp = map_ay(10 ** exp_v)
        lines.append(f'<line x1="{ax0}" y1="{yp:.1f}" x2="{ax1}" y2="{yp:.1f}" stroke="#e2e8f0" stroke-width="0.7"/>')
        lines.append(f'<text x="{ax0 - 4}" y="{yp + 3:.1f}" font-family="DejaVu Sans, sans-serif" font-size="7.2" fill="#475569" text-anchor="end">{lbl}</text>')
    for b in p1_rungs:
        xp = map_ax(b)
        lines.append(f'<line x1="{xp:.1f}" y1="{ay0}" x2="{xp:.1f}" y2="{ay1}" stroke="#f1f5f9" stroke-width="0.7"/>')
        lines.append(f'<text x="{xp:.1f}" y="{ay1 + 12}" font-family="DejaVu Sans, sans-serif" font-size="7.3" fill="#475569" text-anchor="middle">{b}b</text>')
    lines.append(f'<text x="{(ax0 + ax1) / 2}" y="{ay1 + 25}" font-family="DejaVu Sans, sans-serif" font-size="7.6" fill="#1e293b" text-anchor="middle">Curve Bits (12 curves/rung, 288 cells)</text>')

    p1_series = [
        ([p1_s0[b]["median_ecdl_deg"] for b in p1_rungs], "#dc2626", "", "ECDL/g1/ECDH s=0 (100% M-1)"),
        ([p1_s10[b]["median_ecdl_deg"] for b in p1_rungs], "#ea580c", "4,2", "ECDL/g1/ECDH s=M/10"),
        ([p1_s0[b]["median_lw_lb"] for b in p1_rungs], "#2563eb", "2,2", "LW lower bound (M-2s-1)/4"),
        ([4.0 for _ in p1_rungs], "#15803d", "", "Planted deg-4 ctrl (exact 4)"),
    ]
    for idx, (vals, col, dash, label) in enumerate(p1_series):
        pts = " ".join(f"{map_ax(b):.1f},{map_ay(v):.1f}" for b, v in zip(p1_rungs, vals))
        da = f' stroke-dasharray="{dash}"' if dash else ""
        lines.append(f'<polyline fill="none" stroke="{col}" stroke-width="1.6"{da} points="{pts}"/>')
        for b, v in zip(p1_rungs, vals):
            lines.append(f'<circle cx="{map_ax(b):.1f}" cy="{map_ay(v):.1f}" r="2.0" fill="{col}"/>')
        ly = ay0 + 10 + idx * 10.2
        lines.append(f'<rect x="{ax0 + 4}" y="{ly - 6}" width="136" height="9.4" fill="#ffffff" fill-opacity="0.88"/>')
        lines.append(f'<line x1="{ax0 + 7}" y1="{ly - 1.5}" x2="{ax0 + 18}" y2="{ly - 1.5}" stroke="{col}" stroke-width="1.5"{da}/>')
        lines.append(f'<text x="{ax0 + 21}" y="{ly + 1}" font-family="DejaVu Sans, sans-serif" font-size="6.3" fill="#0f172a">{html.escape(label)}</text>')

    # ---------------- Panel B: Panel 2 Weil Ratios vs Degree D (16b..22b) ----------------
    bx0, bx1, by0, by1 = 338, 582, 44, 266
    lines.append(
        f'<rect x="{bx0}" y="{by0}" width="{bx1 - bx0}" height="{by1 - by0}" fill="#ffffff" stroke="#cbd5e1" stroke-width="1"/>'
    )
    lines.append(
        f'<text x="{(bx0 + bx1) / 2}" y="36" font-family="DejaVu Sans, sans-serif" font-size="8.6" font-weight="bold" fill="#1e3a8a" text-anchor="middle">'
        'B. Panel 2: Max Weil Ratio bias/(D/sqrt N)</text>'
    )
    degs = [1, 2, 3, 4, 6, 8]
    p2_by_bd = {(r["bits"], r["degree"]): r for r in meas["panel2_rung_degree_summary"]}
    pos_22 = {r["degree"]: r["weil_ratio"] for r in meas["panel2_posctrl_rows"] if r["bits"] == 22}

    def map_bx(idx_d: int) -> float:
        return bx0 + 14.0 + (idx_d / 5.0) * (bx1 - bx0 - 28.0)

    def map_by(val: float) -> float:
        lv = math.log10(max(val, 0.1))
        # range [0.1, 3000] -> log10 in [-1.0, 3.5]
        return by1 - ((lv - (-1.0)) / 4.5) * (by1 - by0)

    for v, lbl in [(0.1, "0.1"), (1.0, "1"), (5.0, "5"), (100.0, "100"), (1000.0, "10^3")]:
        yp = map_by(v)
        col_g = "#dc2626" if v == 5.0 else "#e2e8f0"
        dash_g = ' stroke-dasharray="4,2"' if v == 5.0 else ""
        lines.append(f'<line x1="{bx0}" y1="{yp:.1f}" x2="{bx1}" y2="{yp:.1f}" stroke="{col_g}" stroke-width="{1.0 if v == 5.0 else 0.7}"{dash_g}/>')
        lines.append(f'<text x="{bx0 - 4}" y="{yp + 3:.1f}" font-family="DejaVu Sans, sans-serif" font-size="7.1" fill="{ "#b91c1c" if v == 5.0 else "#475569" }" text-anchor="end">{lbl}</text>')
    for idx_d, d in enumerate(degs):
        xp = map_bx(idx_d)
        lines.append(f'<line x1="{xp:.1f}" y1="{by0}" x2="{xp:.1f}" y2="{by1}" stroke="#f1f5f9" stroke-width="0.7"/>')
        lines.append(f'<text x="{xp:.1f}" y="{by1 + 12}" font-family="DejaVu Sans, sans-serif" font-size="7.3" fill="#475569" text-anchor="middle">D={d}</text>')
    lines.append(f'<text x="{(bx0 + bx1) / 2}" y="{by1 + 25}" font-family="DejaVu Sans, sans-serif" font-size="7.6" fill="#1e293b" text-anchor="middle">Polynomial Degree D (red line = 5.0 Bonf.)</text>')

    p2_series = [
        ([pos_22[d] for d in degs], "#dc2626", "", "22b planted/cofactor-2 posctrl"),
        ([p2_by_bd[(16, d)]["max_weil_ratio"] for d in degs], "#2563eb", "", "16b ordinary max (0/252 > 5)"),
        ([p2_by_bd[(20, d)]["max_weil_ratio"] for d in degs], "#7c3aed", "4,2", "20b ordinary max (0/252 > 5)"),
        ([p2_by_bd[(22, d)]["max_weil_ratio"] for d in degs], "#15803d", "", "22b ordinary max (0/168 > 5)"),
    ]
    for idx, (vals, col, dash, label) in enumerate(p2_series):
        pts = " ".join(f"{map_bx(i):.1f},{map_by(v):.1f}" for i, v in enumerate(vals))
        da = f' stroke-dasharray="{dash}"' if dash else ""
        lines.append(f'<polyline fill="none" stroke="{col}" stroke-width="1.5"{da} points="{pts}"/>')
        for i, v in enumerate(vals):
            lines.append(f'<circle cx="{map_bx(i):.1f}" cy="{map_by(v):.1f}" r="2.0" fill="{col}"/>')
        ly = by0 + 10 + idx * 10.0
        lines.append(f'<rect x="{bx1 - 134}" y="{ly - 6}" width="131" height="9.2" fill="#ffffff" fill-opacity="0.88"/>')
        lines.append(f'<line x1="{bx1 - 131}" y1="{ly - 1.5}" x2="{bx1 - 120}" y2="{ly - 1.5}" stroke="{col}" stroke-width="1.5"{da}/>')
        lines.append(f'<text x="{bx1 - 117}" y="{ly + 1}" font-family="DejaVu Sans, sans-serif" font-size="6.1" fill="#0f172a">{html.escape(label)}</text>')

    # ---------------- Panel C: Panel 3 Cold ops30 Scaling (12b..18b) ----------------
    cx0, cx1, cy0, cy1 = 630, 864, 44, 266
    lines.append(
        f'<rect x="{cx0}" y="{cy0}" width="{cx1 - cx0}" height="{cy1 - cy0}" fill="#ffffff" stroke="#cbd5e1" stroke-width="1"/>'
    )
    lines.append(
        f'<text x="{(cx0 + cx1) / 2}" y="36" font-family="DejaVu Sans, sans-serif" font-size="8.6" font-weight="bold" fill="#1e3a8a" text-anchor="middle">'
        'C. Panel 3: Cold ops30 (log10) vs Bits</text>'
    )
    p3_rungs = [12, 14, 16, 18]
    p3_by_ba = {(r["bits"], r["arm"]): r for r in meas["panel3_rung_arm_summary"]}

    def map_cx(b: float) -> float:
        return cx0 + (b - 12.0) / 6.0 * (cx1 - cx0)

    def map_cy(val: float) -> float:
        lv = math.log10(max(val, 1000.0))
        # range [10^3, 3e10] -> log10 in [3.0, 10.5]
        return cy1 - ((lv - 3.0) / 7.5) * (cy1 - cy0)

    for exp_v, lbl in [(3, "10^3"), (5, "10^5"), (7, "10^7"), (9, "10^9"), (10, "10^10")]:
        yp = map_cy(10 ** exp_v)
        lines.append(f'<line x1="{cx0}" y1="{yp:.1f}" x2="{cx1}" y2="{yp:.1f}" stroke="#e2e8f0" stroke-width="0.7"/>')
        lines.append(f'<text x="{cx0 - 4}" y="{yp + 3:.1f}" font-family="DejaVu Sans, sans-serif" font-size="7.1" fill="#475569" text-anchor="end">{lbl}</text>')
    for b in p3_rungs:
        xp = map_cx(b)
        lines.append(f'<line x1="{xp:.1f}" y1="{cy0}" x2="{xp:.1f}" y2="{cy1}" stroke="#f1f5f9" stroke-width="0.7"/>')
        lines.append(f'<text x="{xp:.1f}" y="{cy1 + 12}" font-family="DejaVu Sans, sans-serif" font-size="7.3" fill="#475569" text-anchor="middle">{b}b</text>')
    lines.append(f'<text x="{(cx0 + cx1) / 2}" y="{cy1 + 25}" font-family="DejaVu Sans, sans-serif" font-size="7.6" fill="#1e293b" text-anchor="middle">Curve Bits (8 instances/rung, 100% ver.)</text>')

    p3_series = [
        ("ecdl_bivariate_interp_solver", "#dc2626", "", "ECDL interp (alpha=2.00)"),
        ("ecdh_square_interp_solver", "#ea580c", "4,2", "ECDH interp (alpha=2.00)"),
        ("cyclefree_pollard_rho_w16", "#2563eb", "", "W=16 Pollard rho (1.6e5x less)"),
        ("bsgs_plain", "#15803d", "", "BSGS plain (1.7e6x less)"),
    ]
    for idx, (arm, col, dash, label) in enumerate(p3_series):
        vals = [p3_by_ba[(b, arm)]["median_ops30"] for b in p3_rungs]
        pts = " ".join(f"{map_cx(b):.1f},{map_cy(v):.1f}" for b, v in zip(p3_rungs, vals))
        da = f' stroke-dasharray="{dash}"' if dash else ""
        lines.append(f'<polyline fill="none" stroke="{col}" stroke-width="1.6"{da} points="{pts}"/>')
        for b, v in zip(p3_rungs, vals):
            lines.append(f'<circle cx="{map_cx(b):.1f}" cy="{map_cy(v):.1f}" r="2.0" fill="{col}"/>')
        ly = cy0 + 10 + idx * 10.2
        lines.append(f'<rect x="{cx0 + 4}" y="{ly - 6}" width="136" height="9.4" fill="#ffffff" fill-opacity="0.88"/>')
        lines.append(f'<line x1="{cx0 + 7}" y1="{ly - 1.5}" x2="{cx0 + 18}" y2="{ly - 1.5}" stroke="{col}" stroke-width="1.5"{da}/>')
        lines.append(f'<text x="{cx0 + 21}" y="{ly + 1}" font-family="DejaVu Sans, sans-serif" font-size="6.2" fill="#0f172a">{html.escape(label)}</text>')

    lines.append("</svg>\n")
    SVG_PATH.write_text("\n".join(lines), encoding="utf-8")
    assert SVG_PATH.stat().st_size < 65536, f"REPORT.svg >= 64 KiB: {SVG_PATH.stat().st_size}"


def render_pdf() -> None:
    page_w, page_h = A4
    margin = 10 * mm
    content_w = page_w - 2 * margin

    pdfmetrics.registerFont(TTFont("DejaVu", "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf"))
    pdfmetrics.registerFontFamily(
        "DejaVu", normal="DejaVu", bold="DejaVu", italic="DejaVu", boldItalic="DejaVu"
    )
    styles = getSampleStyleSheet()
    base = ParagraphStyle(
        "Base", parent=styles["BodyText"], fontName="DejaVu", fontSize=6.9, leading=9.0,
        spaceAfter=2.2, textColor=colors.HexColor("#172033"),
    )
    h1 = ParagraphStyle(
        "H1", parent=base, fontName="DejaVu", fontSize=10.8, leading=13.2,
        spaceBefore=1, spaceAfter=3.4, keepWithNext=True, textColor=colors.HexColor("#0f172a"),
    )
    h2 = ParagraphStyle(
        "H2", parent=base, fontName="DejaVu", fontSize=8.8, leading=11.0,
        spaceBefore=4.2, spaceAfter=2.0, keepWithNext=True, textColor=colors.HexColor("#123d68"),
    )
    small = ParagraphStyle("Small", parent=base, fontSize=5.5, leading=7.0, spaceAfter=1.0)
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
                        "Figure: Exact subset interpolation degree vs Lange-Winterhof bound and planted deg-4 control (A), exhaustive degree-D Weil ratios at 16b..22b vs planted/cofactor-2 controls (B), and cold ops30 scaling of interpolation vs W=16 Pollard rho and BSGS (C) [pcc:unverified].",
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
                            ("LEFTPADDING", (0, 0), (-1, -1), 2.0),
                            ("RIGHTPADDING", (0, 0), (-1, -1), 2.0),
                            ("TOPPADDING", (0, 0), (-1, -1), 1.3),
                            ("BOTTOMPADDING", (0, 0), (-1, -1), 1.3),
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
