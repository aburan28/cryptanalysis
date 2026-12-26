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
    rungs = [12, 15, 18, 21, 24, 28]
    by_ba = {(r["bits"], r["arm"]): r for r in meas["arm_rung_summary"]}

    w, h = 860, 320
    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">',
        '<rect width="100%" height="100%" fill="#f8fafc"/>',
        '<text x="430" y="20" font-family="DejaVu Sans, sans-serif" font-size="11.5" font-weight="bold" fill="#0f172a" text-anchor="middle">'
        'MAHALANOBIS-VERONESE-MINORS-20261223: Charged FM Scaling (V1-V4 vs Pollard Rho) &amp; Kernel-Retry Breakaway</text>',
    ]

    # Panel A: log10(median FM at I=10) vs bit-rung (12..28)
    lx0, lx1, ly0, ly1 = 56, 412, 44, 268
    lines.append(
        f'<rect x="{lx0}" y="{ly0}" width="{lx1 - lx0}" height="{ly1 - ly0}" fill="#ffffff" stroke="#cbd5e1" stroke-width="1"/>'
    )
    lines.append(
        f'<text x="{(lx0 + lx1) / 2}" y="36" font-family="DejaVu Sans, sans-serif" font-size="9.2" font-weight="bold" fill="#1e3a8a" text-anchor="middle">'
        'A. Median Charged FM (I=10, log10) vs Curve Bits</text>'
    )

    def map_lx(b: float) -> float:
        return lx0 + (b - 12.0) / 16.0 * (lx1 - lx0)

    def map_ly(val: float) -> float:
        lv = math.log10(max(val, 1000.0))
        # range [10^3, 2e8] -> log10 in [3.0, 8.3]
        return ly1 - ((lv - 3.0) / 5.3) * (ly1 - ly0)

    for exp_v, lbl in [(3, "10^3"), (4, "10^4"), (5, "10^5"), (6, "10^6"), (7, "10^7"), (8, "10^8")]:
        yp = map_ly(10 ** exp_v)
        lines.append(f'<line x1="{lx0}" y1="{yp:.1f}" x2="{lx1}" y2="{yp:.1f}" stroke="#e2e8f0" stroke-width="0.7"/>')
        lines.append(
            f'<text x="{lx0 - 5}" y="{yp + 3:.1f}" font-family="DejaVu Sans, sans-serif" font-size="7.5" fill="#475569" text-anchor="end">{lbl}</text>'
        )
    # FM_CAP dashed horizontal line
    y_cap = map_ly(80_000_000.0)
    lines.append(
        f'<line x1="{lx0}" y1="{y_cap:.1f}" x2="{lx1}" y2="{y_cap:.1f}" stroke="#94a3b8" stroke-width="1.0" stroke-dasharray="4,2"/>'
    )
    lines.append(
        f'<text x="{lx0 + 4}" y="{y_cap - 3:.1f}" font-family="DejaVu Sans, sans-serif" font-size="6.8" fill="#64748b">FM_CAP = 8e7 (right-censored LB)</text>'
    )

    for b in rungs:
        xp = map_lx(b)
        lines.append(f'<line x1="{xp:.1f}" y1="{ly0}" x2="{xp:.1f}" y2="{ly1}" stroke="#f1f5f9" stroke-width="0.7"/>')
        lines.append(
            f'<text x="{xp:.1f}" y="{ly1 + 12}" font-family="DejaVu Sans, sans-serif" font-size="7.5" fill="#475569" text-anchor="middle">{b}b</text>'
        )
    lines.append(
        f'<text x="{(lx0 + lx1) / 2}" y="{ly1 + 25}" font-family="DejaVu Sans, sans-serif" font-size="8.0" fill="#1e293b" text-anchor="middle">Prime Group Order Size (bits, 20 curves/rung)</text>'
    )

    series_a = [
        ("V4_gd_defect", "#7c3aed", "4,2", "V4 GD defect-d (highest FM)"),
        ("V3b_apm_3", "#db2777", "3,0", "V3b APM-3 (alpha=1.21)"),
        ("V1_all_2_minors", "#dc2626", "3,0", "V1 all-2-minors (alpha=0.99)"),
        ("V2_gesc_schur", "#ea580c", "4,2", "V2 GESC Schur (alpha=0.95)"),
        ("V3a_apm_2", "#2563eb", "3,0", "V3a APM-2 (alpha=0.94, best minors)"),
        ("randmat_V3a", "#64748b", "2,2", "randmat V3a null (C-struct=0.88)"),
        ("rho_neg_w16", "#15803d", "3,0", "rho_neg_w16 (alpha=0.51, wins all)"),
    ]
    for idx, (arm, col, dash, label) in enumerate(series_a):
        vals = [by_ba[(b, arm)]["median_fm_i10"] for b in rungs]
        pts = " ".join(f"{map_lx(b):.1f},{map_ly(v):.1f}" for b, v in zip(rungs, vals))
        dash_attr = "" if dash == "3,0" else f' stroke-dasharray="{dash}"'
        lines.append(f'<polyline fill="none" stroke="{col}" stroke-width="1.6"{dash_attr} points="{pts}"/>')
        for b, v in zip(rungs, vals):
            lines.append(f'<circle cx="{map_lx(b):.1f}" cy="{map_ly(v):.1f}" r="2.1" fill="{col}"/>')
        ly_leg = ly1 - 76 + idx * 10.2
        lines.append(f'<rect x="{lx1 - 156}" y="{ly_leg - 6.5}" width="152" height="9.6" fill="#ffffff" fill-opacity="0.86"/>')
        lines.append(f'<line x1="{lx1 - 153}" y1="{ly_leg - 2}" x2="{lx1 - 140}" y2="{ly_leg - 2}" stroke="{col}" stroke-width="1.6"{dash_attr}/>')
        lines.append(
            f'<text x="{lx1 - 137}" y="{ly_leg + 0.5}" font-family="DejaVu Sans, sans-serif" font-size="6.6" fill="#0f172a">{html.escape(label)}</text>'
        )

    # Panel B: Median Las Vegas kernel retries (log10) vs bit-rung
    rx0, rx1, ry0, ry1 = 476, 832, 44, 268
    lines.append(
        f'<rect x="{rx0}" y="{ry0}" width="{rx1 - rx0}" height="{ry1 - ry0}" fill="#ffffff" stroke="#cbd5e1" stroke-width="1"/>'
    )
    lines.append(
        f'<text x="{(rx0 + rx1) / 2}" y="36" font-family="DejaVu Sans, sans-serif" font-size="9.2" font-weight="bold" fill="#1e3a8a" text-anchor="middle">'
        'B. Median Kernel Retries (log10) &amp; APM-2/3 Breakaway</text>'
    )

    def map_rx(b: float) -> float:
        return rx0 + (b - 12.0) / 16.0 * (rx1 - rx0)

    def map_ry(val: float) -> float:
        lv = math.log10(max(val, 0.8))
        # range [0.8, 2500] -> log10 in [-0.1, 3.4]
        return ry1 - ((lv - (-0.1)) / 3.5) * (ry1 - ry0)

    for kv, lbl in [(1, "1"), (10, "10"), (100, "100"), (1000, "1000")]:
        yp = map_ry(kv)
        lines.append(f'<line x1="{rx0}" y1="{yp:.1f}" x2="{rx1}" y2="{yp:.1f}" stroke="#e2e8f0" stroke-width="0.7"/>')
        lines.append(
            f'<text x="{rx0 - 5}" y="{yp + 3:.1f}" font-family="DejaVu Sans, sans-serif" font-size="7.5" fill="#475569" text-anchor="end">{lbl}</text>'
        )
    for b in rungs:
        xp = map_rx(b)
        lines.append(f'<line x1="{xp:.1f}" y1="{ry0}" x2="{xp:.1f}" y2="{ry1}" stroke="#f1f5f9" stroke-width="0.7"/>')
        lines.append(
            f'<text x="{xp:.1f}" y="{ry1 + 12}" font-family="DejaVu Sans, sans-serif" font-size="7.5" fill="#475569" text-anchor="middle">{b}b</text>'
        )
    lines.append(
        f'<text x="{(rx0 + rx1) / 2}" y="{ry1 + 25}" font-family="DejaVu Sans, sans-serif" font-size="8.0" fill="#1e293b" text-anchor="middle">Prime Group Order Size (28b capped at FM_CAP)</text>'
    )

    series_b = [
        ("V1_all_2_minors", "#dc2626", "3,0", "V1 all-2-minors (1.5 -> 1110 @ 24b)"),
        ("V4_gd_defect", "#7c3aed", "4,2", "V4 GD defect-d (6.5 -> 1153 @ 21b)"),
        ("V2_gesc_schur", "#ea580c", "4,2", "V2 GESC Schur (1.0 -> 268 @ 24b)"),
        ("V3a_apm_2", "#2563eb", "3,0", "V3a APM-2 (1.0 -> 18 @ 21b -> 36+ @ 28b)"),
        ("V3b_apm_3", "#db2777", "3,0", "V3b APM-3 (1.0 @ 12-18b -> 8 @ 21b)"),
    ]
    for idx, (arm, col, dash, label) in enumerate(series_b):
        vals = [by_ba[(b, arm)]["median_kernels"] for b in rungs]
        pts = " ".join(f"{map_rx(b):.1f},{map_ry(v):.1f}" for b, v in zip(rungs, vals))
        dash_attr = "" if dash == "3,0" else f' stroke-dasharray="{dash}"'
        lines.append(f'<polyline fill="none" stroke="{col}" stroke-width="1.6"{dash_attr} points="{pts}"/>')
        for b, v in zip(rungs, vals):
            lines.append(f'<circle cx="{map_rx(b):.1f}" cy="{map_ry(v):.1f}" r="2.2" fill="{col}"/>')
        ry_leg = ry0 + 11 + idx * 10.5
        lines.append(f'<rect x="{rx0 + 6}" y="{ry_leg - 6.5}" width="182" height="9.8" fill="#ffffff" fill-opacity="0.86"/>')
        lines.append(f'<line x1="{rx0 + 9}" y1="{ry_leg - 2}" x2="{rx0 + 22}" y2="{ry_leg - 2}" stroke="{col}" stroke-width="1.6"{dash_attr}/>')
        lines.append(
            f'<text x="{rx0 + 26}" y="{ry_leg + 0.5}" font-family="DejaVu Sans, sans-serif" font-size="6.7" fill="#0f172a">{html.escape(label)}</text>'
        )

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
        "Base", parent=styles["BodyText"], fontName="DejaVu", fontSize=7.0, leading=9.1,
        spaceAfter=2.4, textColor=colors.HexColor("#172033"),
    )
    h1 = ParagraphStyle(
        "H1", parent=base, fontName="DejaVu", fontSize=11.0, leading=13.6,
        spaceBefore=1, spaceAfter=3.6, keepWithNext=True, textColor=colors.HexColor("#0f172a"),
    )
    h2 = ParagraphStyle(
        "H2", parent=base, fontName="DejaVu", fontSize=8.9, leading=11.2,
        spaceBefore=4.5, spaceAfter=2.2, keepWithNext=True, textColor=colors.HexColor("#123d68"),
    )
    small = ParagraphStyle("Small", parent=base, fontSize=5.6, leading=7.1, spaceAfter=1.0)
    caption = ParagraphStyle(
        "Caption", parent=small, alignment=TA_CENTER, textColor=colors.HexColor("#475569"),
        spaceBefore=1.2, spaceAfter=3.0,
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
                        "Figure: Median charged FM at I=10 across V1-V4, randmat_V3a, and rho_neg_w16 (Panel A), and median kernel-retry breakaway of V3a/V3b (Panel B) [pcc:unverified].",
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
                            ("TOPPADDING", (0, 0), (-1, -1), 1.4),
                            ("BOTTOMPADDING", (0, 0), (-1, -1), 1.4),
                        ]
                    )
                )
                story.append(tbl)
                story.append(Spacer(1, 2.2))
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
