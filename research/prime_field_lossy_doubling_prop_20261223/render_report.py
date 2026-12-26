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
    bits_list = [16, 18, 20, 22, 24]
    p1b = meas["panel1b_ablation"]
    p1a = meas["panel1a_step_summaries"]
    p2b = meas["panel2b_blind_ecdlp"]

    leg_z = []
    bij_z = []
    dedup_l1_z = []
    dedup_l4_z = []
    mitm_ops = []
    rho_ops = []
    sc_ops = []

    for b in bits_list:
        ab = [r for r in p1b if r["bits"] == b]
        leg_z.append(sum(r["legacy_with_rep_max6_z"] for r in ab) / len(ab))
        bij_z.append(sum(r["random_bijection_with_rep_z"] for r in ab) / len(ab))
        s1 = [r for r in p1a if r["bits"] == b and r["L"] == 1][0]
        s4 = [r for r in p1a if r["bits"] == b and r["L"] == 4][0]
        dedup_l1_z.append(s1["max_all36_z_perm"])
        dedup_l4_z.append(s4["max_all36_z_perm"])

        d2 = [r for r in p2b if r["bits"] == b]
        mitm_ops.append(sum(r["bp_mitm_mean_ops30"] for r in d2) / len(d2))
        rho_ops.append(sum(r["rho_mean_ops30"] for r in d2) / len(d2))
        sc_ops.append(sum(r["sidechannel_mean_ops30"] for r in d2) / len(d2))

    w, h = 860, 315
    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">',
        '<rect width="100%" height="100%" fill="#f8fafc"/>',
        '<text x="430" y="20" font-family="DejaVu Sans, sans-serif" font-size="11.5" font-weight="bold" fill="#0f172a" text-anchor="middle">'
        'LOSSY-DOUBLING-PROPAGATION-24B-20261223: 16-Bit Oversampling Diagnosis &amp; Trellis BP Scalar Search vs Pollard Rho</text>',
    ]

    # Left panel: z-score vs bit length (16..24b)
    lx0, lx1, ly0, ly1 = 55, 412, 44, 266
    lines.append(f'<rect x="{lx0}" y="{ly0}" width="{lx1-lx0}" height="{ly1-ly0}" fill="#ffffff" stroke="#cbd5e1" stroke-width="1"/>')
    lines.append(f'<text x="{(lx0+lx1)/2}" y="36" font-family="DejaVu Sans, sans-serif" font-size="9.3" font-weight="bold" fill="#1e3a8a" text-anchor="middle">A. Doubling MI z-Score: With-Replacement vs Kummer-Dedup</text>')

    def map_lx(bv: float) -> float:
        return lx0 + ((bv - 16.0) / 8.0) * (lx1 - lx0)

    def map_ly(zv: float) -> float:
        z_clamp = max(-2.0, min(19.0, zv))
        return ly1 - ((z_clamp - (-2.0)) / 21.0) * (ly1 - ly0)

    for yv in [0.0, 3.5, 5.0, 10.0, 15.0]:
        yp = map_ly(yv)
        col = "#dc2626" if yv == 3.5 else "#e2e8f0"
        dash = ' stroke-dasharray="3,2"' if yv == 3.5 else ""
        lines.append(f'<line x1="{lx0}" y1="{yp:.1f}" x2="{lx1}" y2="{yp:.1f}" stroke="{col}" stroke-width="0.8"{dash}/>')
        lbl = "3.5 gate" if yv == 3.5 else f"{yv:.0f}"
        lines.append(f'<text x="{lx0-5}" y="{yp+2.5:.1f}" font-family="DejaVu Sans, sans-serif" font-size="7.2" fill="#475569" text-anchor="end">{lbl}</text>')
    for bv in bits_list:
        xp = map_lx(bv)
        lines.append(f'<line x1="{xp:.1f}" y1="{ly0}" x2="{xp:.1f}" y2="{ly1}" stroke="#f1f5f9" stroke-width="0.7"/>')
        lines.append(f'<text x="{xp:.1f}" y="{ly1+12}" font-family="DejaVu Sans, sans-serif" font-size="7.5" fill="#475569" text-anchor="middle">{bv}b</text>')
    lines.append(f'<text x="{(lx0+lx1)/2}" y="{ly1+25}" font-family="DejaVu Sans, sans-serif" font-size="8.0" fill="#1e293b" text-anchor="middle">Curve Bit Length b (16 .. 24 bits)</text>')

    series_left = [
        (leg_z, "#b91c1c", "3,0", "Legacy with-rep EC L=1 (17.15 @ 16b -> 1.55 @ 24b)"),
        (bij_z, "#ea580c", "4,2", "With-rep random bijection ctrl (14.74 @ 16b -> -0.69 @ 24b)"),
        (dedup_l1_z, "#2563eb", "3,0", "Kummer-dedup max 36-pair L=1 (1.53 @ 24b)"),
        (dedup_l4_z, "#15803d", "2,2", "Kummer-dedup max 36-pair L=4 (0/72 joint > 3.5 @ 22-24b)"),
    ]
    for idx, (vals, col, dash, label) in enumerate(series_left):
        pts = " ".join(f"{map_lx(b):.1f},{map_ly(v):.1f}" for b, v in zip(bits_list, vals))
        dash_attr = "" if dash == "3,0" else f' stroke-dasharray="{dash}"'
        lines.append(f'<polyline fill="none" stroke="{col}" stroke-width="1.8"{dash_attr} points="{pts}"/>')
        for b, v in zip(bits_list, vals):
            lines.append(f'<circle cx="{map_lx(b):.1f}" cy="{map_ly(v):.1f}" r="2.3" fill="{col}"/>')
        ly_leg = ly0 + 12 + idx * 11.5
        lines.append(f'<rect x="{lx0+88}" y="{ly_leg-7.5}" width="262" height="10.5" fill="#ffffff" fill-opacity="0.86"/>')
        lines.append(f'<line x1="{lx0+90}" y1="{ly_leg-2.5}" x2="{lx0+104}" y2="{ly_leg-2.5}" stroke="{col}" stroke-width="1.8"{dash_attr}/>')
        lines.append(f'<text x="{lx0+108}" y="{ly_leg}" font-family="DejaVu Sans, sans-serif" font-size="6.9" fill="#0f172a">{html.escape(label)}</text>')

    # Right panel: Blind ECDLP ops30 (log10) across 16..24b
    rx0, rx1, ry0, ry1 = 474, 830, 44, 266
    lines.append(f'<rect x="{rx0}" y="{ry0}" width="{rx1-rx0}" height="{ry1-ry0}" fill="#ffffff" stroke="#cbd5e1" stroke-width="1"/>')
    lines.append(f'<text x="{(rx0+rx1)/2}" y="36" font-family="DejaVu Sans, sans-serif" font-size="9.3" font-weight="bold" fill="#1e3a8a" text-anchor="middle">B. Cold Blind ECDLP Cost (Mean ops30 = M+S+30I, log10)</text>')

    def map_rx(bv: float) -> float:
        return rx0 + ((bv - 16.0) / 8.0) * (rx1 - rx0)

    def map_ry(val: float) -> float:
        lv = math.log10(max(val, 1000.0))
        # [10^3, 3*10^5] -> [3.0, 5.4]
        return ry1 - ((lv - 3.0) / 2.4) * (ry1 - ry0)

    for exp_v, lbl in [(3.0, "10^3"), (3.5, "3.2e3"), (4.0, "10^4"), (4.5, "3.2e4"), (5.0, "10^5")]:
        yp = map_ry(10 ** exp_v)
        lines.append(f'<line x1="{rx0}" y1="{yp:.1f}" x2="{rx1}" y2="{yp:.1f}" stroke="#e2e8f0" stroke-width="0.7"/>')
        lines.append(f'<text x="{rx0-5}" y="{yp+2.5:.1f}" font-family="DejaVu Sans, sans-serif" font-size="7.2" fill="#475569" text-anchor="end">{lbl}</text>')
    for bv in bits_list:
        xp = map_rx(bv)
        lines.append(f'<line x1="{xp:.1f}" y1="{ry0}" x2="{xp:.1f}" y2="{ry1}" stroke="#f1f5f9" stroke-width="0.7"/>')
        lines.append(f'<text x="{xp:.1f}" y="{ry1+12}" font-family="DejaVu Sans, sans-serif" font-size="7.5" fill="#475569" text-anchor="middle">{bv}b</text>')
    lines.append(f'<text x="{(rx0+rx1)/2}" y="{ry1+25}" font-family="DejaVu Sans, sans-serif" font-size="8.0" fill="#1e293b" text-anchor="middle">Curve Bit Length b (16 .. 24 bits)</text>')

    series_right = [
        (mitm_ops, "#b91c1c", "3,0", "endpoint_bp_mitm_dlp (134.9k ops30 @ 24b; 0.000b BP bias)"),
        (rho_ops, "#15803d", "3,0", "cyclefree_pollard_rho (49.0k ops30 @ 24b; 2.75x cheaper)"),
        (sc_ops, "#2563eb", "4,2", "planted_sidechannel_bp (2.56k ops30, 4.4 us, 100% rec)"),
    ]
    for idx, (vals, col, dash, label) in enumerate(series_right):
        pts = " ".join(f"{map_rx(b):.1f},{map_ry(v):.1f}" for b, v in zip(bits_list, vals))
        dash_attr = "" if dash == "3,0" else f' stroke-dasharray="{dash}"'
        lines.append(f'<polyline fill="none" stroke="{col}" stroke-width="1.9"{dash_attr} points="{pts}"/>')
        for b, v in zip(bits_list, vals):
            lines.append(f'<circle cx="{map_rx(b):.1f}" cy="{map_ry(v):.1f}" r="2.4" fill="{col}"/>')
        ry_leg = ry0 + 12 + idx * 12
        lines.append(f'<rect x="{rx0+6}" y="{ry_leg-7.5}" width="268" height="10.5" fill="#ffffff" fill-opacity="0.86"/>')
        lines.append(f'<line x1="{rx0+8}" y1="{ry_leg-2.5}" x2="{rx0+22}" y2="{ry_leg-2.5}" stroke="{col}" stroke-width="1.9"{dash_attr}/>')
        lines.append(f'<text x="{rx0+26}" y="{ry_leg}" font-family="DejaVu Sans, sans-serif" font-size="6.9" fill="#0f172a">{html.escape(label)}</text>')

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
        "Base", parent=styles["BodyText"], fontName="DejaVu", fontSize=6.9, leading=9.0,
        spaceAfter=2.4, textColor=colors.HexColor("#172033"),
    )
    h1 = ParagraphStyle(
        "H1", parent=base, fontName="DejaVu", fontSize=11.0, leading=13.5,
        spaceBefore=1, spaceAfter=3.5, keepWithNext=True, textColor=colors.HexColor("#0f172a"),
    )
    h2 = ParagraphStyle(
        "H2", parent=base, fontName="DejaVu", fontSize=8.9, leading=11.0,
        spaceBefore=4.5, spaceAfter=2.2, keepWithNext=True, textColor=colors.HexColor("#123d68"),
    )
    small = ParagraphStyle("Small", parent=base, fontSize=5.5, leading=6.9, spaceAfter=1.0)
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
                        "Figure: Diagnosis of 16-bit with-replacement doubling z-spike vs Kummer-deduplicated multi-step null (Panel A) and blind ECDLP ops30 cost (Panel B) [pcc:unverified].",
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
