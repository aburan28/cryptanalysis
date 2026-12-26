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
    svg_w, svg_h = 740, 310
    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{svg_w}" height="{svg_h}" viewBox="0 0 {svg_w} {svg_h}">',
        '<rect width="100%" height="100%" fill="#ffffff"/>',
        f'<text x="{svg_w / 2:.1f}" y="19" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="11.0" font-weight="bold" fill="#0f172a">BIN-ECC2K-TORELLI-CARRIER-N11-N13: Calibration vs Faithful-Rung Density Bounds &amp; Moduli Gaps</text>',
    ]

    p_y0, p_y1 = 44, 244
    ph = p_y1 - p_y0

    # Panel A: Observed n=7 Positive Control Rate vs Faithful n=11,13 CP-95% Upper Bounds (log10)
    ax0, ax1 = 46, 260
    aw = ax1 - ax0
    lines.append(
        f'<text x="{(ax0 + ax1) / 2:.1f}" y="36" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="8.8" font-weight="bold" fill="#1e293b">A. Carrier Density (log10)</text>'
    )
    ay_min, ay_max = -7.2, -3.5

    def map_ya(val: float) -> float:
        lv = max(ay_min, min(ay_max, math.log10(max(val, 1e-10))))
        return p_y0 + ph * (1.0 - (lv - ay_min) / (ay_max - ay_min))

    for exp_v, lbl in [(-4, "1e-4"), (-5, "1e-5"), (-6, "1e-6"), (-7, "1e-7")]:
        yp = map_ya(10.0**exp_v)
        lines.append(f'<line x1="{ax0}" y1="{yp:.1f}" x2="{ax1}" y2="{yp:.1f}" stroke="#e2e8f0" stroke-width="0.9"/>')
        lines.append(
            f'<text x="{ax0 - 4}" y="{yp + 3:.1f}" text-anchor="end" font-family="DejaVu Sans, sans-serif" font-size="7.4" fill="#475569">{lbl}</text>'
        )

    n7_rate = 1536.0 / 25165824.0
    n7_rand_rate = (MEAS["panel1_hyp7_random_e0_hits"] + MEAS["panel1_hyp7_random_e1_hits"]) / (
        2.0 * MEAS["panel1_hyp7_random_samples"]
    )
    a_bars = [
        ("n=7 Ex", n7_rate, "#16a34a", "6.1e-5"),
        ("n=7 Rnd", n7_rand_rate, "#22c55e", f"{n7_rand_rate:.1e}"),
        ("Trig CP", MEAS["panel3_trigonal_pooled_cp95_upper"], "#f59e0b", "2.0e-5"),
        ("Exc CP", MEAS["panel2_excess_genus_pooled_cp95_upper"], "#0ea5e9", "7.5e-6"),
        ("ExG CP", MEAS["panel2_exact_genus_pooled_cp95_upper"], "#2563eb", "3.7e-7"),
    ]
    agw = aw / len(a_bars)
    abw = 24.0
    for idx, (lbl, val, col, vtxt) in enumerate(a_bars):
        cx = ax0 + (idx + 0.5) * agw
        yt = map_ya(val)
        lines.append(
            f'<rect x="{cx - abw / 2:.1f}" y="{yt:.1f}" width="{abw:.1f}" height="{p_y1 - yt:.1f}" fill="{col}" opacity="0.90" rx="1.2"/>'
        )
        lines.append(
            f'<text x="{cx:.1f}" y="{p_y1 + 12}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="7.3" fill="#0f172a">{html.escape(lbl)}</text>'
        )
        lines.append(
            f'<text x="{cx:.1f}" y="{yt - 3:.1f}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="6.8" fill="#334155">{html.escape(vtxt)}</text>'
        )

    # Panel B: Faithful Census Sample Sizes by Family & Genus (log10 curves, 0 hits throughout)
    bx0, bx1 = 304, 512
    bw_tot = bx1 - bx0
    lines.append(
        f'<text x="{(bx0 + bx1) / 2:.1f}" y="36" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="8.8" font-weight="bold" fill="#1e293b">B. Faithful Sample Size (0 Hits)</text>'
    )
    by_min, by_max = 4.0, 7.0

    def map_yb(val: float) -> float:
        lv = max(by_min, min(by_max, math.log10(max(val, 1.0))))
        return p_y0 + ph * (1.0 - (lv - by_min) / (by_max - by_min))

    for val, lbl in [(1e4, "10k"), (1e5, "100k"), (1e6, "1M"), (4e6, "4M")]:
        yp = map_yb(val)
        lines.append(f'<line x1="{bx0}" y1="{yp:.1f}" x2="{bx1}" y2="{yp:.1f}" stroke="#e2e8f0" stroke-width="0.9"/>')
        lines.append(
            f'<text x="{bx0 - 4}" y="{yp + 3:.1f}" text-anchor="end" font-family="DejaVu Sans, sans-serif" font-size="7.4" fill="#475569">{lbl}</text>'
        )

    b_bars = [
        ("n11 g10", 4_000_000, "#2563eb", "4.0M"),
        ("n13 g12", 4_000_000, "#2563eb", "4.0M"),
        ("n11 g11-12", 200_000, "#0ea5e9", "200k"),
        ("n13 g13-14", 200_000, "#0ea5e9", "200k"),
        ("Trig g10-12", 150_000, "#f59e0b", "150k"),
    ]
    bgw = bw_tot / len(b_bars)
    bbw = 24.0
    for idx, (lbl, val, col, vtxt) in enumerate(b_bars):
        cx = bx0 + (idx + 0.5) * bgw
        yt = map_yb(val)
        lines.append(
            f'<rect x="{cx - bbw / 2:.1f}" y="{yt:.1f}" width="{bbw:.1f}" height="{p_y1 - yt:.1f}" fill="{col}" opacity="0.90" rx="1.2"/>'
        )
        lines.append(
            f'<text x="{cx:.1f}" y="{p_y1 + 12}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="7.0" fill="#0f172a">{html.escape(lbl)}</text>'
        )
        lines.append(
            f'<text x="{cx:.1f}" y="{yt - 3:.1f}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="6.8" fill="#334155">{html.escape(vtxt)}</text>'
        )

    # Panel C: Lean-Proved Torelli vs Hyperelliptic Moduli Dimension Gaps (log10)
    cx0, cx1 = 556, 728
    cw = cx1 - cx0
    lines.append(
        f'<text x="{(cx0 + cx1) / 2:.1f}" y="36" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="8.8" font-weight="bold" fill="#1e293b">C. Moduli Codim Gap (log10)</text>'
    )
    cy_min, cy_max = 1.0, 4.2

    def map_yc(val: float) -> float:
        lv = max(cy_min, min(cy_max, math.log10(max(val, 1.0))))
        return p_y0 + ph * (1.0 - (lv - cy_min) / (cy_max - cy_min))

    for val, lbl in [(10, "10"), (100, "100"), (1000, "1k"), (10000, "10k")]:
        yp = map_yc(val)
        lines.append(f'<line x1="{cx0}" y1="{yp:.1f}" x2="{cx1}" y2="{yp:.1f}" stroke="#e2e8f0" stroke-width="0.9"/>')
        lines.append(
            f'<text x="{cx0 - 4}" y="{yp + 3:.1f}" text-anchor="end" font-family="DejaVu Sans, sans-serif" font-size="7.4" fill="#475569">{lbl}</text>'
        )

    c_groups = [
        ("g=10", 28, 36),
        ("g=12", 45, 55),
        ("g=14", 66, 78),
        ("g=130", 8128, 8256),
    ]
    cgw = cw / len(c_groups)
    cbw = 13.0
    for idx, (lbl, tg, hg) in enumerate(c_groups):
        cx = cx0 + (idx + 0.5) * cgw
        lines.append(
            f'<text x="{cx:.1f}" y="{p_y1 + 12}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="7.3" fill="#0f172a">{lbl}</text>'
        )
        for bi, (val, col) in enumerate([(tg, "#7c3aed"), (hg, "#dc2626")]):
            bx = cx + (bi - 0.5) * (cbw + 2.0) - cbw / 2.0
            yt = map_yc(val)
            lines.append(
                f'<rect x="{bx:.1f}" y="{yt:.1f}" width="{cbw:.1f}" height="{p_y1 - yt:.1f}" fill="{col}" opacity="0.90" rx="1.1"/>'
            )
        lines.append(
            f'<text x="{cx:.1f}" y="{map_yc(hg) - 3:.1f}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="6.6" fill="#334155">{tg}/{hg}</text>'
        )

    # Legends
    leg = [
        ("n=7 Pos Ctrl (structured)", "#16a34a", 24),
        ("Faithful Hyp Exact-g", "#2563eb", 160),
        ("Faithful Hyp Excess-g", "#0ea5e9", 286),
        ("Trigonal C3,m", "#f59e0b", 412),
        ("Torelli Gap", "#7c3aed", 514),
        ("Hyperelliptic Gap", "#dc2626", 600),
    ]
    for lbl, col, lx in leg:
        lines.append(f'<rect x="{lx}" y="274" width="8" height="7" fill="{col}" rx="1"/>')
        lines.append(
            f'<text x="{lx + 11}" y="281" font-family="DejaVu Sans, sans-serif" font-size="7.3" fill="#334155">{html.escape(lbl)}</text>'
        )

    lines.append(
        '<text x="370" y="299" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="7.3" fill="#475569">All empirical numbers [pcc:unverified]. Panel 1: 1,536/1,536 hyp7 pos ctrl; Panel 2: 0/8.4M faithful hyp; Panel 3: 0/150k non-hyp trigonal; 45 Lean 4 theorems.</text>'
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
        leading=8.4,
        spaceAfter=2.1,
        textColor=colors.HexColor("#172033"),
    )
    h1 = ParagraphStyle(
        "H1", parent=base, fontSize=10.3, leading=12.6, spaceBefore=1, spaceAfter=2.8, textColor=colors.HexColor("#0f172a")
    )
    h2 = ParagraphStyle(
        "H2", parent=base, fontSize=8.3, leading=10.2, spaceBefore=3.8, spaceAfter=1.5, textColor=colors.HexColor("#123d68")
    )
    tc = ParagraphStyle("TC", parent=base, fontSize=4.6, leading=5.7, spaceAfter=0)

    page_w, page_h = A4
    margin = 8.5 * mm
    content_w = page_w - 2 * margin
    doc = BaseDocTemplate(
        str(PDF_OUT), pagesize=A4, leftMargin=margin, rightMargin=margin, topMargin=margin, bottomMargin=margin
    )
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
                story.append(Spacer(1, 2.6))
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
                            ("LEFTPADDING", (0, 0), (-1, -1), 1.3),
                            ("RIGHTPADDING", (0, 0), (-1, -1), 1.3),
                            ("TOPPADDING", (0, 0), (-1, -1), 1.1),
                            ("BOTTOMPADDING", (0, 0), (-1, -1), 1.1),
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
