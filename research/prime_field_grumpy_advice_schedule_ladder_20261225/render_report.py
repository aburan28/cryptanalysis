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
        f'<text x="{svg_w / 2:.1f}" y="19" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="11.0" font-weight="bold" fill="#0f172a">GRUMPY-ADVICE-SCHEDULE-LADDER-20261225: Store-All Constant Ladder (2^10..2^20) &amp; E(Fp) T_sel Advice</text>',
    ]

    p_y0, p_y1 = 44, 246
    ph = p_y1 - p_y0

    # Panel A: Panel 1 Certified Exact c = E[steps]/sqrt(l) at 2^20 (Plain vs Negation)
    ax0, ax1 = 42, 248
    aw = ax1 - ax0
    lines.append(
        f'<text x="{(ax0 + ax1) / 2:.1f}" y="36" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="8.8" font-weight="bold" fill="#1e293b">A. Panel 1: Exact c at 2^20</text>'
    )

    def map_y_c(v: float) -> float:
        cl = max(0.75, min(1.60, v))
        return p_y0 + ph * (1.0 - (cl - 0.75) / 0.85)

    for gv in [0.80, 1.00, 1.10, 1.25, 1.50]:
        yp = map_y_c(gv)
        col = "#94a3b8" if abs(gv - 1.10) < 1e-6 else "#e2e8f0"
        dash = ' stroke-dasharray="3,2"' if abs(gv - 1.10) < 1e-6 else ""
        lines.append(
            f'<line x1="{ax0}" y1="{yp:.1f}" x2="{ax1}" y2="{yp:.1f}" stroke="{col}" stroke-width="0.9"{dash}/>'
        )
        lines.append(
            f'<text x="{ax0 - 4}" y="{yp + 3:.1f}" text-anchor="end" font-family="DejaVu Sans, sans-serif" font-size="7.4" fill="#475569">{gv:.2f}</text>'
        )

    p1_20 = {(r["schedule"], r["arm"]): r["exact_c"] for r in MEAS["panel1_rows"] if r["rung"] == "2^20"}
    scheds = ["bsgs_standard", "grumpy_giants_1g", "grumpy_giants_2g", "grumpy_giants_3g_tiered"]
    s_lbls = ["BSGS", "1g", "2g", "3g-T"]
    gw = aw / 4.0
    bw = 14.0
    for si, (sk, slbl) in enumerate(zip(scheds, s_lbls)):
        cx = ax0 + (si + 0.5) * gw
        lines.append(
            f'<text x="{cx:.1f}" y="{p_y1 + 12}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="7.8" fill="#0f172a">{slbl}</text>'
        )
        for bi, (arm, col) in enumerate([("plain", "#2563eb"), ("negation", "#16a34a")]):
            val = p1_20[(sk, arm)]
            bx = cx + (bi - 0.5) * (bw + 2.0) - bw / 2.0
            yt = map_y_c(val)
            lines.append(
                f'<rect x="{bx:.1f}" y="{yt:.1f}" width="{bw:.1f}" height="{p_y1 - yt:.1f}" fill="{col}" opacity="0.90" rx="1.1"/>'
            )
            lines.append(
                f'<text x="{bx + bw / 2:.1f}" y="{yt - 2.5:.1f}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="6.4" fill="#1e293b">{val:.2f}</text>'
            )

    # Panel B: Panel 2 Amortized (U=256) ops30 across 20b, 22b, 24b (log10)
    bx0, bx1 = 294, 514
    bw_tot = bx1 - bx0
    lines.append(
        f'<text x="{(bx0 + bx1) / 2:.1f}" y="36" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="8.8" font-weight="bold" fill="#1e293b">B. Panel 2: Amort256 ops30 (log)</text>'
    )

    ry_min, ry_max = 4.0, 5.25
    def map_y_ops(val: float) -> float:
        lv = max(ry_min, min(ry_max, math.log10(max(val, 1.0))))
        return p_y0 + ph * (1.0 - (lv - ry_min) / (ry_max - ry_min))

    for gv, lbl in [(1e4, "10k"), (2e4, "20k"), (5e4, "50k"), (1e5, "100k")]:
        yp = map_y_ops(gv)
        lines.append(f'<line x1="{bx0}" y1="{yp:.1f}" x2="{bx1}" y2="{yp:.1f}" stroke="#e2e8f0" stroke-width="0.9"/>')
        lines.append(
            f'<text x="{bx0 - 4}" y="{yp + 3:.1f}" text-anchor="end" font-family="DejaVu Sans, sans-serif" font-size="7.4" fill="#475569">{lbl}</text>'
        )

    p2 = {(r["bits"], r["arm"]): r for r in MEAS["panel2_rows"]}
    rungs = [20, 22, 24]
    arms_b = [
        ("bl_reselected_065T", "#16a34a"),
        ("bl_reselected_075T", "#0ea5e9"),
        ("bl_standard_advice", "#2563eb"),
        ("cyclefree_pollard_rho_w16", "#64748b"),
        ("bl_random_null", "#dc2626"),
    ]
    rgw = bw_tot / len(rungs)
    rbw = 9.5
    for ri, b in enumerate(rungs):
        cx = bx0 + (ri + 0.5) * rgw
        lines.append(
            f'<text x="{cx:.1f}" y="{p_y1 + 12}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="7.8" fill="#0f172a">{b}b</text>'
        )
        for ai, (arm_k, col) in enumerate(arms_b):
            val = p2[(b, arm_k)]["mean_amort256_total_ops30"]
            bx = cx + (ai - 2.0) * (rbw + 1.5) - rbw / 2.0
            yt = map_y_ops(val)
            lines.append(
                f'<rect x="{bx:.1f}" y="{yt:.1f}" width="{rbw:.1f}" height="{p_y1 - yt:.1f}" fill="{col}" opacity="0.90" rx="1.1"/>'
            )

    # Panel C: Panel 2 Corrigan-Gibbs-Kogan TMD Product S*T^2/N (Round 3, 24b)
    cx0, cx1 = 556, 728
    cw = cx1 - cx0
    lines.append(
        f'<text x="{(cx0 + cx1) / 2:.1f}" y="36" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="8.8" font-weight="bold" fill="#1e293b">C. 24b TMD S*T^2/N (R3)</text>'
    )

    def map_y_tmd(v: float) -> float:
        cl = max(0.0, min(50.0, v))
        return p_y0 + ph * (1.0 - cl / 50.0)

    for gv in [0.0, 10.0, 20.0, 30.0, 40.0, 50.0]:
        yp = map_y_tmd(gv)
        lines.append(f'<line x1="{cx0}" y1="{yp:.1f}" x2="{cx1}" y2="{yp:.1f}" stroke="#e2e8f0" stroke-width="0.9"/>')
        lines.append(
            f'<text x="{cx0 - 4}" y="{yp + 3:.1f}" text-anchor="end" font-family="DejaVu Sans, sans-serif" font-size="7.4" fill="#475569">{int(gv)}</text>'
        )

    c_bars = [
        ("1.0T", p2[(24, "bl_standard_advice")]["tmd_prod_s_active_r3"], "#2563eb"),
        ("0.65a", p2[(24, "bl_reselected_065T")]["tmd_prod_s_active_r3"], "#16a34a"),
        ("0.65pk", p2[(24, "bl_reselected_065T")]["tmd_prod_s_peak_r3"], "#f59e0b"),
        ("0.75a", p2[(24, "bl_reselected_075T")]["tmd_prod_s_active_r3"], "#0ea5e9"),
        ("0.75pk", p2[(24, "bl_reselected_075T")]["tmd_prod_s_peak_r3"], "#ea580c"),
    ]
    cgw = cw / len(c_bars)
    cbw = 20.0
    for ci, (lbl, val, col) in enumerate(c_bars):
        cx = cx0 + (ci + 0.5) * cgw
        yt = map_y_tmd(val)
        bh = max(2.0, p_y1 - yt)
        lines.append(
            f'<rect x="{cx - cbw / 2:.1f}" y="{p_y1 - bh:.1f}" width="{cbw:.1f}" height="{bh:.1f}" fill="{col}" opacity="0.90" rx="1.2"/>'
        )
        lines.append(
            f'<text x="{cx:.1f}" y="{p_y1 + 12}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="7.2" fill="#0f172a">{lbl}</text>'
        )
        lines.append(
            f'<text x="{cx:.1f}" y="{p_y1 - bh - 3:.1f}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="6.8" fill="#334155">{val:.1f}</text>'
        )

    # Legends
    leg_a = [("Plain Z/lZ", "#2563eb"), ("Negation +-x", "#16a34a")]
    lx = 36
    for lbl, col in leg_a:
        lines.append(f'<rect x="{lx}" y="274" width="8" height="7" fill="{col}" rx="1"/>')
        lines.append(
            f'<text x="{lx + 11}" y="281" font-family="DejaVu Sans, sans-serif" font-size="7.3" fill="#334155">{html.escape(lbl)}</text>'
        )
        lx += 82

    leg_b = [
        ("0.65T", "#16a34a"),
        ("0.75T", "#0ea5e9"),
        ("1.00T", "#2563eb"),
        ("Cold Rho", "#64748b"),
        ("Rand Null", "#dc2626"),
    ]
    lx = 274
    for lbl, col in leg_b:
        lines.append(f'<rect x="{lx}" y="274" width="8" height="7" fill="{col}" rx="1"/>')
        lines.append(
            f'<text x="{lx + 11}" y="281" font-family="DejaVu Sans, sans-serif" font-size="7.3" fill="#334155">{html.escape(lbl)}</text>'
        )
        lx += 58 if "T" in lbl else 68

    lines.append(
        '<text x="370" y="300" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="7.3" fill="#475569">All numbers [pcc:unverified]. Panel 1: 48 exhaustive cells (2^10..2^20) + 98,304 MC targets; Panel 2: 6 E(Fp) curves / 7,680 verified solves; 36 Lean 4 theorems.</text>'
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
    pdfmetrics.registerFontFamily(
        "DejaVu", normal="DejaVu", bold="DejaVu", italic="DejaVu", boldItalic="DejaVu"
    )

    styles = getSampleStyleSheet()
    base = ParagraphStyle(
        "Base",
        parent=styles["BodyText"],
        fontName="DejaVu",
        fontSize=6.4,
        leading=8.3,
        spaceAfter=2.0,
        textColor=colors.HexColor("#172033"),
    )
    h1 = ParagraphStyle(
        "H1",
        parent=base,
        fontSize=10.2,
        leading=12.4,
        spaceBefore=1,
        spaceAfter=2.8,
        textColor=colors.HexColor("#0f172a"),
    )
    h2 = ParagraphStyle(
        "H2",
        parent=base,
        fontSize=8.2,
        leading=10.0,
        spaceBefore=3.8,
        spaceAfter=1.5,
        textColor=colors.HexColor("#123d68"),
    )
    tc = ParagraphStyle("TC", parent=base, fontSize=4.5, leading=5.5, spaceAfter=0)

    page_w, page_h = A4
    margin = 8.5 * mm
    content_w = page_w - 2 * margin
    doc = BaseDocTemplate(
        str(PDF_OUT),
        pagesize=A4,
        leftMargin=margin,
        rightMargin=margin,
        topMargin=margin,
        bottomMargin=margin,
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
