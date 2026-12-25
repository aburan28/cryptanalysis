#!/usr/bin/env python3
"""Render REPORT.svg and REPORT.pdf (< 64 KiB each) from results/measurements.json and REPORT.md.

Document-generation glue only: performs zero curve arithmetic or claim validation.
"""
from __future__ import annotations

import html
import json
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
        f'<text x="{svg_w / 2:.1f}" y="19" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="10.8" font-weight="bold" fill="#0f172a">BIN-HALVING-RHO-STEP-20261225: sect113r1 Step Cost, Collision Inflation &amp; Net ns/useful_step</text>',
    ]

    p_y0, p_y1 = 44, 246
    ph = p_y1 - p_y0

    # Panel A: sect113r1 ns/step ratio vs affine_batched_add across W in {1, 16, 64}
    ax0, ax1 = 42, 250
    aw = ax1 - ax0
    lines.append(
        f'<text x="{(ax0 + ax1) / 2:.1f}" y="36" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="8.6" font-weight="bold" fill="#1e293b">A. sect113r1 ns/step Ratio</text>'
    )

    def map_y_a(v: float) -> float:
        cl = max(0.0, min(1.80, v))
        return p_y0 + ph * (1.0 - cl / 1.80)

    for gv in [0.0, 0.5, 1.0, 1.5]:
        yp = map_y_a(gv)
        col = "#94a3b8" if abs(gv - 1.0) < 1e-6 else "#e2e8f0"
        dash = ' stroke-dasharray="3,2"' if abs(gv - 1.0) < 1e-6 else ""
        lines.append(
            f'<line x1="{ax0}" y1="{yp:.1f}" x2="{ax1}" y2="{yp:.1f}" stroke="{col}" stroke-width="0.9"{dash}/>'
        )
        lines.append(
            f'<text x="{ax0 - 4}" y="{yp + 3:.1f}" text-anchor="end" font-family="DejaVu Sans, sans-serif" font-size="7.3" fill="#475569">{gv:.1f}x</text>'
        )

    p1 = {(r["w"], r["arm"]): r["ratio_vs_affine"] for r in MEAS["panel1_rows"]}
    ws = [1, 16, 64]
    arms_a = [
        ("zw_mixed_p25", "#0ea5e9"),
        ("zw_mixed_p50", "#2563eb"),
        ("zw_mixed_p75", "#16a34a"),
        ("ld_projective_add_rho", "#f59e0b"),
        ("halving_only_degenerate_ctrl", "#94a3b8"),
    ]
    gw = aw / len(ws)
    bw = 10.0
    for wi, w in enumerate(ws):
        cx = ax0 + (wi + 0.5) * gw
        lines.append(
            f'<text x="{cx:.1f}" y="{p_y1 + 12}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="7.8" fill="#0f172a">W={w}</text>'
        )
        for ai, (ak, col) in enumerate(arms_a):
            val = p1[(w, ak)]
            bx = cx + (ai - 2.0) * (bw + 1.5) - bw / 2.0
            yt = map_y_a(val)
            lines.append(
                f'<rect x="{bx:.1f}" y="{yt:.1f}" width="{bw:.1f}" height="{max(1.5, p_y1 - yt):.1f}" fill="{col}" opacity="0.90" rx="1.0"/>'
            )

    # Panel B: Panel 2 E[steps]/sqrt(r) across n in {23, 29, 37, 43}
    bx0, bx1 = 294, 502
    bw_tot = bx1 - bx0
    lines.append(
        f'<text x="{(bx0 + bx1) / 2:.1f}" y="36" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="8.6" font-weight="bold" fill="#1e293b">B. Panel 2: E[steps]/sqrt(r)</text>'
    )

    def map_y_b(v: float) -> float:
        cl = max(0.70, min(1.60, v))
        return p_y0 + ph * (1.0 - (cl - 0.70) / 0.90)

    for gv in [0.80, 1.00, 1.20, 1.40, 1.60]:
        yp = map_y_b(gv)
        col = "#94a3b8" if abs(gv - 1.00) < 1e-6 else "#e2e8f0"
        dash = ' stroke-dasharray="3,2"' if abs(gv - 1.00) < 1e-6 else ""
        lines.append(
            f'<line x1="{bx0}" y1="{yp:.1f}" x2="{bx1}" y2="{yp:.1f}" stroke="{col}" stroke-width="0.9"{dash}/>'
        )
        lines.append(
            f'<text x="{bx0 - 4}" y="{yp + 3:.1f}" text-anchor="end" font-family="DejaVu Sans, sans-serif" font-size="7.3" fill="#475569">{gv:.2f}</text>'
        )

    p2 = {(r["n"], r["arm"]): r["mean_c_over_sqrt_r"] for r in MEAS["panel2_rows"]}
    ns = [23, 29, 37, 43]
    arms_b = [
        ("affine_batched_add_rho", "#475569"),
        ("zw_mixed_p25", "#0ea5e9"),
        ("zw_mixed_p50", "#2563eb"),
        ("zw_mixed_p75", "#16a34a"),
    ]
    xs_b = [bx0 + (i + 0.5) * (bw_tot / len(ns)) for i in range(len(ns))]
    for ni, nval in enumerate(ns):
        lines.append(
            f'<text x="{xs_b[ni]:.1f}" y="{p_y1 + 12}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="7.8" fill="#0f172a">n={nval}</text>'
        )
    for ak, col in arms_b:
        pts = [(xs_b[ni], map_y_b(p2[(nval, ak)])) for ni, nval in enumerate(ns)]
        poly = " ".join(f"{x:.1f},{y:.1f}" for x, y in pts)
        lines.append(f'<polyline points="{poly}" fill="none" stroke="{col}" stroke-width="1.8"/>')
        for x, y in pts:
            lines.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="2.7" fill="{col}"/>')

    # Panel C: Combined Net ns/useful_step (sect113r1 * n=43 steps) across W in {1, 16, 64}
    cx0, cx1 = 548, 728
    cw = cx1 - cx0
    lines.append(
        f'<text x="{(cx0 + cx1) / 2:.1f}" y="36" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="8.6" font-weight="bold" fill="#1e293b">C. Net ns/useful_step</text>'
    )

    def map_y_c(v: float) -> float:
        cl = max(0.60, min(1.15, v))
        return p_y0 + ph * (1.0 - (cl - 0.60) / 0.55)

    for gv in [0.70, 0.85, 0.95, 1.00, 1.10]:
        yp = map_y_c(gv)
        if abs(gv - 0.95) < 1e-6:
            col, dash = "#16a34a", ' stroke-dasharray="3,2"'
        elif abs(gv - 1.00) < 1e-6:
            col, dash = "#dc2626", ' stroke-dasharray="3,2"'
        else:
            col, dash = "#e2e8f0", ""
        lines.append(
            f'<line x1="{cx0}" y1="{yp:.1f}" x2="{cx1}" y2="{yp:.1f}" stroke="{col}" stroke-width="0.9"{dash}/>'
        )
        lines.append(
            f'<text x="{cx0 - 4}" y="{yp + 3:.1f}" text-anchor="end" font-family="DejaVu Sans, sans-serif" font-size="7.1" fill="#475569">{gv:.2f}</text>'
        )

    comb = {(r["w"], r["arm"]): r["net_ratio_n43"] for r in MEAS["combined_net_rows"]}
    arms_c = [
        ("zw_mixed_p25", "#0ea5e9"),
        ("zw_mixed_p50", "#2563eb"),
        ("zw_mixed_p75", "#16a34a"),
    ]
    cgw = cw / len(ws)
    cbw = 13.0
    for wi, w in enumerate(ws):
        cx = cx0 + (wi + 0.5) * cgw
        lines.append(
            f'<text x="{cx:.1f}" y="{p_y1 + 12}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="7.8" fill="#0f172a">W={w}</text>'
        )
        for ai, (ak, col) in enumerate(arms_c):
            val = comb[(w, ak)]
            bx = cx + (ai - 1.0) * (cbw + 2.0) - cbw / 2.0
            yt = map_y_c(val)
            lines.append(
                f'<rect x="{bx:.1f}" y="{yt:.1f}" width="{cbw:.1f}" height="{max(2.0, p_y1 - yt):.1f}" fill="{col}" opacity="0.90" rx="1.1"/>'
            )
            lines.append(
                f'<text x="{bx + cbw / 2:.1f}" y="{yt - 2.5:.1f}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="6.1" fill="#1e293b">{val:.2f}</text>'
            )

    # Legend
    leg = [
        ("Aff (pH=0)", "#475569"),
        ("pH=0.25", "#0ea5e9"),
        ("pH=0.50", "#2563eb"),
        ("pH=0.75", "#16a34a"),
        ("LD Proj", "#f59e0b"),
        ("Pure Halv (pH=1)", "#94a3b8"),
    ]
    lx = 62
    for lbl, col in leg:
        lines.append(f'<rect x="{lx}" y="274" width="8" height="7" fill="{col}" rx="1"/>')
        lines.append(
            f'<text x="{lx + 11}" y="281" font-family="DejaVu Sans, sans-serif" font-size="7.3" fill="#334155">{html.escape(lbl)}</text>'
        )
        lx += 105 if len(lbl) > 8 else 82

    lines.append(
        '<text x="370" y="300" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="7.2" fill="#475569">All numbers [pcc:unverified]. Panel 1: sect113r1 (AA&lt;=0.32%); Panel 2: 4,096/4,096 DP-replayed solves (n=23..43), 0 pure-halving collisions; 41 Lean 4 theorems.</text>'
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
        fontSize=6.3,
        leading=8.1,
        spaceAfter=1.9,
        textColor=colors.HexColor("#172033"),
    )
    h1 = ParagraphStyle(
        "H1",
        parent=base,
        fontSize=10.0,
        leading=12.2,
        spaceBefore=1,
        spaceAfter=2.6,
        textColor=colors.HexColor("#0f172a"),
    )
    h2 = ParagraphStyle(
        "H2",
        parent=base,
        fontSize=8.0,
        leading=9.8,
        spaceBefore=3.5,
        spaceAfter=1.4,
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
                story.append(Spacer(1, 2.4))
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
                story.append(Spacer(1, 2.2))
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
