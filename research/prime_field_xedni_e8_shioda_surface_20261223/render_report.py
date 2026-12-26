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
    primes = [19, 31, 61, 101, 257, 509, 1009, 2003, 4093]
    p2a = meas["panel2a_random_tuples"]
    p3 = meas["panel3_blind_ecdlp_vs_rho"]

    k8_hits = []
    k9_hits = []
    k9_sols = []
    xed_fpm = []
    rho_fpm = []
    for pv in primes:
        r8 = [r for r in p2a if r["p"] == pv and r["k"] == 8]
        r9 = [r for r in p2a if r["p"] == pv and r["k"] == 9]
        k8_hits.append(sum(r["hit_prob"] for r in r8) / len(r8))
        k9_hits.append(sum(r["hit_prob"] for r in r9) / len(r9))
        k9_sols.append(sum(r["mean_sols_per_tuple"] for r in r9) / len(r9))
        d3 = [r for r in p3 if r["p"] == pv]
        xed_fpm.append(sum(r["xedni_mean_fpm"] for r in d3) / len(d3))
        rho_fpm.append(sum(r["rho_mean_fpm"] for r in d3) / len(d3))

    w, h = 860, 320
    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">',
        '<rect width="100%" height="100%" fill="#f8fafc"/>',
        '<text x="430" y="21" font-family="DejaVu Sans, sans-serif" font-size="12" font-weight="bold" fill="#0f172a" text-anchor="middle">'
        'XEDNI-E8-SHIODA-SURFACE-20261223: Shioda-Tate E_8 Surface Lift Decay (k = 8, 9) &amp; Cold Blind ECDLP Cost vs Pollard Rho</text>',
    ]

    # Left panel: Hit probability & mean k=9 solutions vs log10(p)
    lx0, lx1, ly0, ly1 = 55, 410, 46, 270
    lines.append(f'<rect x="{lx0}" y="{ly0}" width="{lx1-lx0}" height="{ly1-ly0}" fill="#ffffff" stroke="#cbd5e1" stroke-width="1"/>')
    lines.append(f'<text x="{(lx0+lx1)/2}" y="38" font-family="DejaVu Sans, sans-serif" font-size="9.5" font-weight="bold" fill="#1e3a8a" text-anchor="middle">A. Non-Isotrivial Lift Rate vs Prime p (log scale)</text>')

    lp_min, lp_max = math.log10(19.0), math.log10(4093.0)

    def map_lx(pv: float) -> float:
        return lx0 + (math.log10(pv) - lp_min) / (lp_max - lp_min) * (lx1 - lx0)

    def map_ly(val: float) -> float:
        lv = math.log10(max(val, 0.04))
        # range [0.04, 2.5] -> log10 in [-1.4, 0.4]
        return ly1 - ((lv - (-1.4)) / 1.8) * (ly1 - ly0)

    for yv, lbl in [(0.05, "0.05"), (0.1, "0.10"), (0.25, "0.25"), (0.5, "0.50"), (1.0, "1.00"), (2.0, "2.00")]:
        yp = map_ly(yv)
        lines.append(f'<line x1="{lx0}" y1="{yp:.1f}" x2="{lx1}" y2="{yp:.1f}" stroke="#e2e8f0" stroke-width="0.7"/>')
        lines.append(f'<text x="{lx0-5}" y="{yp+3:.1f}" font-family="DejaVu Sans, sans-serif" font-size="7.5" fill="#475569" text-anchor="end">{lbl}</text>')
    for pv in [19, 61, 257, 1009, 4093]:
        xp = map_lx(pv)
        lines.append(f'<line x1="{xp:.1f}" y1="{ly0}" x2="{xp:.1f}" y2="{ly1}" stroke="#f1f5f9" stroke-width="0.7"/>')
        lines.append(f'<text x="{xp:.1f}" y="{ly1+12}" font-family="DejaVu Sans, sans-serif" font-size="7.5" fill="#475569" text-anchor="middle">{pv}</text>')
    lines.append(f'<text x="{(lx0+lx1)/2}" y="{ly1+25}" font-family="DejaVu Sans, sans-serif" font-size="8.2" fill="#1e293b" text-anchor="middle">Field Prime p (19 .. 4093)</text>')

    thy_232 = [min(2.2, 232.0 / p) for p in primes]
    series_left = [
        (k8_hits, "#2563eb", "3,0", "k=8 P_hit (square 24=24 mod 2D gauge -> 1.00)"),
        (k9_sols, "#b91c1c", "3,0", "k=9 mean sols/tuple (alpha_sol = 0.85 > 0.50)"),
        (k9_hits, "#ea580c", "4,2", "k=9 P_hit (alpha_hit = 0.72 > 0.50 gate)"),
        (thy_232, "#64748b", "2,2", "JKSSS 232/p asymptotic envelope (0/640 ctrl)"),
    ]
    for idx, (vals, col, dash, label) in enumerate(series_left):
        pts = " ".join(f"{map_lx(p):.1f},{map_ly(v):.1f}" for p, v in zip(primes, vals))
        dash_attr = "" if dash == "3,0" else f' stroke-dasharray="{dash}"'
        lines.append(f'<polyline fill="none" stroke="{col}" stroke-width="1.8"{dash_attr} points="{pts}"/>')
        for p, v in zip(primes, vals):
            lines.append(f'<circle cx="{map_lx(p):.1f}" cy="{map_ly(v):.1f}" r="2.3" fill="{col}"/>')
        ly_leg = ly1 - 46 + idx * 11
        lines.append(f'<rect x="{lx0+6}" y="{ly_leg-7}" width="225" height="10.5" fill="#ffffff" fill-opacity="0.82"/>')
        lines.append(f'<line x1="{lx0+8}" y1="{ly_leg-2}" x2="{lx0+22}" y2="{ly_leg-2}" stroke="{col}" stroke-width="1.8"{dash_attr}/>')
        lines.append(f'<text x="{lx0+26}" y="{ly_leg+0.5}" font-family="DejaVu Sans, sans-serif" font-size="7.1" fill="#0f172a">{html.escape(label)}</text>')

    # Right panel: Blind ECDLP mean F_p multiplications (log10)
    rx0, rx1, ry0, ry1 = 475, 830, 46, 270
    lines.append(f'<rect x="{rx0}" y="{ry0}" width="{rx1-rx0}" height="{ry1-ry0}" fill="#ffffff" stroke="#cbd5e1" stroke-width="1"/>')
    lines.append(f'<text x="{(rx0+rx1)/2}" y="38" font-family="DejaVu Sans, sans-serif" font-size="9.5" font-weight="bold" fill="#1e3a8a" text-anchor="middle">B. Cold Blind ECDLP Cost (Mean F_p Muls, log10)</text>')

    def map_rx(pv: float) -> float:
        return rx0 + (math.log10(pv) - lp_min) / (lp_max - lp_min) * (rx1 - rx0)

    def map_ry(val: float) -> float:
        lv = math.log10(max(val, 1000.0))
        # range [10^3, 3*10^5] -> log10 in [3.0, 5.5]
        return ry1 - ((lv - 3.0) / 2.5) * (ry1 - ry0)

    for exp_v, lbl in [(3.0, "10^3"), (3.5, "3.2e3"), (4.0, "10^4"), (4.5, "3.2e4"), (5.0, "10^5"), (5.5, "3.2e5")]:
        yp = map_ry(10 ** exp_v)
        lines.append(f'<line x1="{rx0}" y1="{yp:.1f}" x2="{rx1}" y2="{yp:.1f}" stroke="#e2e8f0" stroke-width="0.7"/>')
        lines.append(f'<text x="{rx0-5}" y="{yp+3:.1f}" font-family="DejaVu Sans, sans-serif" font-size="7.5" fill="#475569" text-anchor="end">{lbl}</text>')
    for pv in [19, 61, 257, 1009, 4093]:
        xp = map_rx(pv)
        lines.append(f'<line x1="{xp:.1f}" y1="{ry0}" x2="{xp:.1f}" y2="{ry1}" stroke="#f1f5f9" stroke-width="0.7"/>')
        lines.append(f'<text x="{xp:.1f}" y="{ry1+12}" font-family="DejaVu Sans, sans-serif" font-size="7.5" fill="#475569" text-anchor="middle">{pv}</text>')
    lines.append(f'<text x="{(rx0+rx1)/2}" y="{ry1+25}" font-family="DejaVu Sans, sans-serif" font-size="8.2" fill="#1e293b" text-anchor="middle">Field Prime p (19 .. 4093)</text>')

    series_right = [
        (xed_fpm, "#b91c1c", "3,0", "xedni_e8_surface_blind_dlp (173.8k FpM @ p=4093)"),
        (rho_fpm, "#15803d", "3,0", "cyclefree_pollard_rho (19.9k FpM @ p=4093; 8.75x faster)"),
    ]
    for idx, (vals, col, dash, label) in enumerate(series_right):
        pts = " ".join(f"{map_rx(p):.1f},{map_ry(v):.1f}" for p, v in zip(primes, vals))
        lines.append(f'<polyline fill="none" stroke="{col}" stroke-width="1.9" points="{pts}"/>')
        for p, v in zip(primes, vals):
            lines.append(f'<circle cx="{map_rx(p):.1f}" cy="{map_ry(v):.1f}" r="2.4" fill="{col}"/>')
        ry_leg = ry0 + 13 + idx * 13
        lines.append(f'<line x1="{rx0+8}" y1="{ry_leg-3}" x2="{rx0+22}" y2="{ry_leg-3}" stroke="{col}" stroke-width="1.9"/>')
        lines.append(f'<text x="{rx0+26}" y="{ry_leg}" font-family="DejaVu Sans, sans-serif" font-size="7.2" fill="#0f172a">{html.escape(label)}</text>')

    lines.append("</svg>\n")
    SVG_PATH.write_text("\n".join(lines), encoding="utf-8")
    assert SVG_PATH.stat().st_size < 65536, f"REPORT.svg >= 64 KiB: {SVG_PATH.stat().st_size}"


def render_pdf() -> None:
    page_w, page_h = A4
    margin = 11 * mm
    content_w = page_w - 2 * margin

    pdfmetrics.registerFont(TTFont("DejaVu", "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf"))
    pdfmetrics.registerFontFamily(
        "DejaVu", normal="DejaVu", bold="DejaVu", italic="DejaVu", boldItalic="DejaVu"
    )
    styles = getSampleStyleSheet()
    base = ParagraphStyle(
        "Base", parent=styles["BodyText"], fontName="DejaVu", fontSize=7.1, leading=9.3,
        spaceAfter=2.6, textColor=colors.HexColor("#172033"),
    )
    h1 = ParagraphStyle(
        "H1", parent=base, fontName="DejaVu", fontSize=11.5, leading=14.2,
        spaceBefore=1, spaceAfter=4, keepWithNext=True, textColor=colors.HexColor("#0f172a"),
    )
    h2 = ParagraphStyle(
        "H2", parent=base, fontName="DejaVu", fontSize=9.2, leading=11.5,
        spaceBefore=5, spaceAfter=2.5, keepWithNext=True, textColor=colors.HexColor("#123d68"),
    )
    small = ParagraphStyle("Small", parent=base, fontSize=5.8, leading=7.3, spaceAfter=1.2)
    caption = ParagraphStyle(
        "Caption", parent=small, alignment=TA_CENTER, textColor=colors.HexColor("#475569"),
        spaceBefore=1.5, spaceAfter=3.5,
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
                        "Figure: Shioda-Tate E_8 surface lift probability decay (Panel A) and cold blind ECDLP cost vs cyclefree_pollard_rho (Panel B) [pcc:unverified].",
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
                            ("LEFTPADDING", (0, 0), (-1, -1), 2.2),
                            ("RIGHTPADDING", (0, 0), (-1, -1), 2.2),
                            ("TOPPADDING", (0, 0), (-1, -1), 1.5),
                            ("BOTTOMPADDING", (0, 0), (-1, -1), 1.5),
                        ]
                    )
                )
                story.append(tbl)
                story.append(Spacer(1, 2.5))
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
