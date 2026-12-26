#!/usr/bin/env python3
"""Render REPORT.svg and REPORT.pdf (< 64 KiB each) from results/measurements.json,
results/koblitz_floor_maps.json, and REPORT.md.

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
MAPS = json.loads((ROOT / "results" / "koblitz_floor_maps.json").read_text(encoding="utf-8"))
SVG_OUT = ROOT / "REPORT.svg"
PDF_OUT = ROOT / "REPORT.pdf"


def render_svg() -> None:
    svg_w, svg_h = 740, 315
    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{svg_w}" height="{svg_h}" viewBox="0 0 {svg_w} {svg_h}">',
        '<rect width="100%" height="100%" fill="#ffffff"/>',
        f'<text x="{svg_w / 2:.1f}" y="18" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="10.4" font-weight="bold" fill="#0f172a">EXP-BIN-KOBLITZ-VOLCANO-FLOOR-001: Volcano Parity, Endomorphism Blowup &amp; K-163/K-283 Cost</text>',
    ]

    p_y0, p_y1 = 44, 244
    ph = p_y1 - p_y0

    # ---------- Panel A: Multi-Level Ratio vs Crater L=0 (with +-1.5% A/A and +-3% TOST bands) ----------
    ax0, ax1 = 44, 254
    aw = ax1 - ax0
    lines.append(
        f'<text x="{(ax0 + ax1) / 2:.1f}" y="35" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="8.4" font-weight="bold" fill="#1e293b">A. Panel 1: Level / Crater Ratio (TOST +-3%)</text>'
    )

    def map_y_a(v: float) -> float:
        cl = max(0.95, min(1.05, v))
        return p_y0 + ph * (1.0 - (cl - 0.95) / 0.10)

    # Shaded +-3% TOST band and +-1.5% A/A band
    lines.append(
        f'<rect x="{ax0}" y="{map_y_a(1.03):.1f}" width="{aw}" height="{map_y_a(0.97) - map_y_a(1.03):.1f}" fill="#dcfce7" opacity="0.55"/>'
    )
    lines.append(
        f'<rect x="{ax0}" y="{map_y_a(1.015):.1f}" width="{aw}" height="{map_y_a(0.985) - map_y_a(1.015):.1f}" fill="#bae6fd" opacity="0.55"/>'
    )
    for gv in [0.96, 0.97, 0.985, 1.00, 1.015, 1.03, 1.04]:
        yp = map_y_a(gv)
        col = "#0f172a" if abs(gv - 1.0) < 1e-6 else ("#16a34a" if abs(abs(gv - 1.0) - 0.03) < 1e-6 else "#cbd5e1")
        dash = "" if abs(gv - 1.0) < 1e-6 else ' stroke-dasharray="2.5,2"'
        lines.append(
            f'<line x1="{ax0}" y1="{yp:.1f}" x2="{ax1}" y2="{yp:.1f}" stroke="{col}" stroke-width="0.8"{dash}/>'
        )
        if gv in (0.96, 0.97, 1.00, 1.03, 1.04):
            lines.append(
                f'<text x="{ax0 - 4}" y="{yp + 2.8:.1f}" text-anchor="end" font-family="DejaVu Sans, sans-serif" font-size="6.9" fill="#475569">{gv:.2f}</text>'
            )

    curves = MEAS["panel1_curves"]
    lvl_cols = ["#0284c7", "#2563eb", "#7c3aed", "#dc2626"]
    gw = aw / len(curves)
    for ci, c in enumerate(curves):
        cx = ax0 + (ci + 0.5) * gw
        lines.append(
            f'<text x="{cx:.1f}" y="{p_y1 + 11}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="7.5" fill="#0f172a">m={c["m"]}</text>'
        )
        # A/A dot (hollow square)
        aa_r = c["aa"]["ratio"]
        ya = map_y_a(aa_r)
        lines.append(
            f'<rect x="{cx - 16:.1f}" y="{ya - 2.8:.1f}" width="5.6" height="5.6" fill="#ffffff" stroke="#0f172a" stroke-width="1.2"/>'
        )
        # TOST level dots
        tosts = c["tost_3pct"]
        for ti, t in enumerate(tosts):
            xt = cx - 4 + ti * 9.0
            yt = map_y_a(t["ratio_vs_crater"])
            col = lvl_cols[(ti + 1) % len(lvl_cols)]
            lines.append(f'<circle cx="{xt:.1f}" cy="{yt:.1f}" r="3.1" fill="{col}"/>')
        # tau speedup annotation at bottom of column
        tsp = c["crater_tau_rho"]["speedup_vs_neg"]
        lines.append(
            f'<text x="{cx:.1f}" y="{p_y1 + 21}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="6.3" fill="#0369a1">tau {tsp:.1f}x</text>'
        )

    # ---------- Panel B: Minimum Non-Integer Endomorphism Degree log10(d_min(c)) ----------
    bx0, bx1 = 298, 506
    bw_tot = bx1 - bx0
    lines.append(
        f'<text x="{(bx0 + bx1) / 2:.1f}" y="35" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="8.4" font-weight="bold" fill="#1e293b">B. Endomorphism Degree Floor log10(d_min)</text>'
    )

    def map_y_b(v: float) -> float:
        cl = max(0.0, min(10.5, v))
        return p_y0 + ph * (1.0 - cl / 10.5)

    for gv in [0, 2, 4, 6, 8, 10]:
        yp = map_y_b(float(gv))
        lines.append(
            f'<line x1="{bx0}" y1="{yp:.1f}" x2="{bx1}" y2="{yp:.1f}" stroke="#e2e8f0" stroke-width="0.8"/>'
        )
        lines.append(
            f'<text x="{bx0 - 4}" y="{yp + 2.8:.1f}" text-anchor="end" font-family="DejaVu Sans, sans-serif" font-size="6.9" fill="#475569">10^{gv}</text>'
        )

    endo_items = [
        ("L0\nc=1", 2, "#16a34a"),
        ("K37\nc=73", 9326, "#0284c7"),
        ("130\nc=263", 121046, "#2563eb"),
        ("K51\nc=271", 128522, "#4f46e5"),
        ("K41\nc=409", 292742, "#7c3aed"),
        ("K283\n1697", 5039666, "#ea580c"),
        ("K163\n45641", 3645426542, "#dc2626"),
    ]
    egw = bw_tot / len(endo_items)
    ebw = 18.0
    for idx, (lbl, dval, col) in enumerate(endo_items):
        cx = bx0 + (idx + 0.5) * egw
        lv = math.log10(dval)
        yt = map_y_b(lv)
        lines.append(
            f'<rect x="{cx - ebw / 2:.1f}" y="{yt:.1f}" width="{ebw:.1f}" height="{max(2.5, p_y1 - yt):.1f}" fill="{col}" opacity="0.88" rx="1.2"/>'
        )
        lines.append(
            f'<text x="{cx:.1f}" y="{yt - 2.5:.1f}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="5.9" fill="#1e293b">{lv:.1f}</text>'
        )
        p1_lbl, p2_lbl = lbl.split("\n")
        lines.append(
            f'<text x="{cx:.1f}" y="{p_y1 + 10}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="6.2" fill="#0f172a">{p1_lbl}</text>'
        )
        lines.append(
            f'<text x="{cx:.1f}" y="{p_y1 + 19}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="5.7" fill="#64748b">{p2_lbl}</text>'
        )

    # ---------- Panel C: Charged 5-Arm Cost Ratio vs Crater tau-rho (K-163 & K-283) ----------
    cx0, cx1 = 550, 728
    cw = cx1 - cx0
    lines.append(
        f'<text x="{(cx0 + cx1) / 2:.1f}" y="35" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="8.4" font-weight="bold" fill="#1e293b">C. K-163 &amp; K-283 Cost vs tau-Rho</text>'
    )

    def map_y_c(v: float) -> float:
        cl = max(0.0, min(18.0, v))
        return p_y0 + ph * (1.0 - cl / 18.0)

    for gv in [0, 1, 5, 10, 15]:
        yp = map_y_c(float(gv))
        col = "#16a34a" if gv == 1 else "#e2e8f0"
        dash = ' stroke-dasharray="2.5,2"' if gv == 1 else ""
        lines.append(
            f'<line x1="{cx0}" y1="{yp:.1f}" x2="{cx1}" y2="{yp:.1f}" stroke="{col}" stroke-width="0.8"{dash}/>'
        )
        lines.append(
            f'<text x="{cx0 - 4}" y="{yp + 2.8:.1f}" text-anchor="end" font-family="DejaVu Sans, sans-serif" font-size="6.9" fill="#475569">{gv}x</text>'
        )

    k163_m = next(r for r in MAPS["floor_velu_maps"] if r["curve"] == "K-163")["five_arm_cost"]
    k283_m = next(r for r in MAPS["floor_velu_maps"] if r["curve"] == "K-283")["five_arm_cost"]
    c_groups = [
        (
            "K-163",
            [
                ("tau", 1.0, "#16a34a"),
                ("asc+tau", 1.0, "#0ea5e9"),
                ("c_neg", k163_m["step_ratio_floor_vs_crater_tau"] * (k163_m["crater_neg_step_ns"] / k163_m["crater_tau_step_ns"]), "#f59e0b"),
                ("f_neg", k163_m["wall_ratio_floor_vs_crater_tau"], "#dc2626"),
            ],
        ),
        (
            "K-283",
            [
                ("tau", 1.0, "#16a34a"),
                ("asc+tau", 1.0, "#0ea5e9"),
                ("c_neg", k283_m["step_ratio_floor_vs_crater_tau"] * (k283_m["crater_neg_step_ns"] / k283_m["crater_tau_step_ns"]), "#f59e0b"),
                ("f_neg", k283_m["wall_ratio_floor_vs_crater_tau"], "#dc2626"),
            ],
        ),
    ]
    cgw = cw / 2.0
    cbw = 14.0
    for gi, (clbl, bars) in enumerate(c_groups):
        gx = cx0 + (gi + 0.5) * cgw
        lines.append(
            f'<text x="{gx:.1f}" y="{p_y1 + 11}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="7.5" fill="#0f172a">{clbl}</text>'
        )
        for bi, (_blbl, val, col) in enumerate(bars):
            bx = gx + (bi - 1.5) * (cbw + 2.5) - cbw / 2.0
            yt = map_y_c(val)
            lines.append(
                f'<rect x="{bx:.1f}" y="{yt:.1f}" width="{cbw:.1f}" height="{max(2.0, p_y1 - yt):.1f}" fill="{col}" opacity="0.90" rx="1.1"/>'
            )
            if bi in (0, 3):
                lines.append(
                    f'<text x="{bx + cbw / 2:.1f}" y="{yt - 2.5:.1f}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="6.0" fill="#1e293b">{val:.1f}x</text>'
                )

    # Legend & footer
    leg = [
        ("A/A Ctrl", "#0f172a"),
        ("L1a / L1b / L2 Levels", "#2563eb"),
        ("Crater tau-Rho (1.0x)", "#16a34a"),
        ("Ascend+tau (1.0x)", "#0ea5e9"),
        ("Crater Neg-Rho", "#f59e0b"),
        ("Floor Neg-Rho", "#dc2626"),
    ]
    lx = 36
    for lbl, col in leg:
        lines.append(f'<rect x="{lx}" y="276" width="8" height="7" fill="{col}" rx="1"/>')
        lines.append(
            f'<text x="{lx + 11}" y="283" font-family="DejaVu Sans, sans-serif" font-size="7.0" fill="#334155">{html.escape(lbl)}</text>'
        )
        lx += 116 if len(lbl) > 14 else 98

    lines.append(
        '<text x="370" y="303" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="6.9" fill="#475569">All numbers [pcc:unverified]. Panel 1: 4/4 A/A &lt;=0.71%, 10/10 TOST +-3% pass; Panel 2: 7,616/7,616 map checks (K-163 11.83x, K-283 14.74x); 65 Lean 4 theorems.</text>'
    )
    lines.append("</svg>")
    SVG_OUT.write_text("\n".join(lines) + "\n", encoding="utf-8")


def inline_md(text: str) -> str:
    text = html.escape(text)
    text = re.sub(r"\*\*([^*]+)\*\*", r"<b>\1</b>", text)
    text = re.sub(r"`([^`]+)`", r"<font name='DejaVu' size='5.6'>\1</font>", text)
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
        fontSize=6.2,
        leading=7.9,
        spaceAfter=1.8,
        textColor=colors.HexColor("#172033"),
    )
    h1 = ParagraphStyle(
        "H1",
        parent=base,
        fontSize=9.6,
        leading=11.6,
        spaceBefore=1,
        spaceAfter=2.4,
        textColor=colors.HexColor("#0f172a"),
    )
    h2 = ParagraphStyle(
        "H2",
        parent=base,
        fontSize=7.8,
        leading=9.4,
        spaceBefore=3.2,
        spaceAfter=1.3,
        textColor=colors.HexColor("#123d68"),
    )
    h3 = ParagraphStyle(
        "H3",
        parent=base,
        fontSize=6.9,
        leading=8.4,
        spaceBefore=2.4,
        spaceAfter=1.0,
        textColor=colors.HexColor("#1e293b"),
    )
    tc = ParagraphStyle("TC", parent=base, fontSize=4.6, leading=5.6, spaceAfter=0)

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
                story.append(Spacer(1, 2.2))
                inserted_svg = True
            story.append(Paragraph(inline_md(line[3:]), h2))
            i += 1
            continue
        if line.startswith("### "):
            story.append(Paragraph(inline_md(line[4:]), h3))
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
                story.append(Spacer(1, 2.0))
            continue
        if line.startswith("- ") or re.match(r"^\d+\.\s", line):
            bullet = line[2:] if line.startswith("- ") else line
            prefix = "• " if line.startswith("- ") else ""
            story.append(Paragraph(prefix + inline_md(bullet), base))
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
