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
        f'<text x="{svg_w / 2:.1f}" y="19" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="11.2" font-weight="bold" fill="#0f172a">ML-LEARNABILITY-BEAM-AUDIT-20261225: Learnability Controls, EXP-ECDLP-9f7772 Cost &amp; Latent Additivity</text>',
    ]

    p_y0, p_y1 = 44, 248
    ph = p_y1 - p_y0

    # Panel A: Panel 1 Held-Out Accuracy (Positive Controls vs Genuine E(F_p) vs Null)
    ax0, ax1 = 42, 248
    aw = ax1 - ax0
    lines.append(f'<text x="{(ax0 + ax1) / 2:.1f}" y="36" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="9.0" font-weight="bold" fill="#1e293b">A. Panel 1: Log-Bit Accuracy</text>')

    def map_y_acc(v: float) -> float:
        cl = max(0.40, min(1.04, v))
        return p_y0 + ph * (1.0 - (cl - 0.40) / 0.64)

    for gv in [0.40, 0.50, 0.70, 0.90, 1.00]:
        yp = map_y_acc(gv)
        col = "#94a3b8" if abs(gv - 0.50) < 1e-6 else "#e2e8f0"
        dash = ' stroke-dasharray="3,2"' if abs(gv - 0.50) < 1e-6 else ""
        lines.append(f'<line x1="{ax0}" y1="{yp:.1f}" x2="{ax1}" y2="{yp:.1f}" stroke="{col}" stroke-width="0.9"{dash}/>')
        lines.append(f'<text x="{ax0 - 4}" y="{yp + 3:.1f}" text-anchor="end" font-family="DejaVu Sans, sans-serif" font-size="7.6" fill="#475569">{int(round(gv * 100))}%</text>')

    comps = {(r["target"], r["learner"]): r for r in MEAS["panel1_comparisons"]}
    cof2 = {r["learner"]: r["acc"] for r in MEAS["panel1_cofactor2_summary"]}
    learners = ["mlp_h32", "gbdt_32x3", "logreg_l2"]
    l_labels = ["MLP", "GBDT", "LogReg"]
    gw = aw / 3.0
    bw = 11.0
    for li, (lk, llbl) in enumerate(zip(learners, l_labels)):
        cx = ax0 + (li + 0.5) * gw
        lines.append(f'<text x="{cx:.1f}" y="{p_y1 + 12}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="8.0" fill="#0f172a">{llbl}</text>')
        gen_mean = sum(comps[(t, lk)]["genuine_acc"] for t in ("lsb", "msb", "parity")) / 3.0
        null_mean = sum(comps[(t, lk)]["null_acc"] for t in ("lsb", "msb", "parity")) / 3.0
        bars = [
            (cof2[lk], "#16a34a"),
            (gen_mean, "#2563eb"),
            (null_mean, "#94a3b8"),
        ]
        for bi, (val, col) in enumerate(bars):
            bx = cx + (bi - 1.0) * (bw + 2.0) - bw / 2.0
            yt = map_y_acc(val)
            lines.append(f'<rect x="{bx:.1f}" y="{yt:.1f}" width="{bw:.1f}" height="{p_y1 - yt:.1f}" fill="{col}" opacity="0.90" rx="1.1"/>')

    # Panel B: Panel 2 EXP-ECDLP-9f7772 Amortized ops30 across 12b..18b (log10)
    bx0, bx1 = 294, 514
    bw_tot = bx1 - bx0
    lines.append(f'<text x="{(bx0 + bx1) / 2:.1f}" y="36" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="9.0" font-weight="bold" fill="#1e293b">B. Panel 2: Amortized ops30 (log)</text>')

    ry_min, ry_max = 2.5, 5.9
    def map_y_ops(val: float) -> float:
        lv = max(ry_min, min(ry_max, math.log10(max(val, 1.0))))
        return p_y0 + ph * (1.0 - (lv - ry_min) / (ry_max - ry_min))

    for gv, lbl in [(1e3, "1k"), (1e4, "10k"), (1e5, "100k"), (5e5, "500k")]:
        yp = map_y_ops(gv)
        lines.append(f'<line x1="{bx0}" y1="{yp:.1f}" x2="{bx1}" y2="{yp:.1f}" stroke="#e2e8f0" stroke-width="0.9"/>')
        lines.append(f'<text x="{bx0 - 4}" y="{yp + 3:.1f}" text-anchor="end" font-family="DejaVu Sans, sans-serif" font-size="7.6" fill="#475569">{lbl}</text>')

    p2 = {(r["bits"], r["arm"]): r for r in MEAS["panel2_rows"]}
    rungs = [12, 14, 16, 18]
    arms_b = [
        ("bsgs_plain", "#16a34a"),
        ("bernstein_lange_advice", "#0ea5e9"),
        ("cyclefree_pollard_rho", "#2563eb"),
        ("exp_9f7772_beam8_hybrid", "#dc2626"),
    ]
    rgw = bw_tot / len(rungs)
    rbw = 9.0
    for ri, b in enumerate(rungs):
        cx = bx0 + (ri + 0.5) * rgw
        lines.append(f'<text x="{cx:.1f}" y="{p_y1 + 12}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="8.0" fill="#0f172a">{b}b</text>')
        for ai, (arm_k, col) in enumerate(arms_b):
            val = p2[(b, arm_k)]["mean_amort_ops30"]
            bx = cx + (ai - 1.5) * (rbw + 1.5) - rbw / 2.0
            yt = map_y_ops(val)
            lines.append(f'<rect x="{bx:.1f}" y="{yt:.1f}" width="{rbw:.1f}" height="{p_y1 - yt:.1f}" fill="{col}" opacity="0.90" rx="1.1"/>')

    # Panel C: Panel 3 Held-Out Latent Linearization R^2_corr
    cx0, cx1 = 556, 728
    cw = cx1 - cx0
    lines.append(f'<text x="{(cx0 + cx1) / 2:.1f}" y="36" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="9.0" font-weight="bold" fill="#1e293b">C. Panel 3: Held-Out R²_corr</text>')

    def map_y_r2(v: float) -> float:
        cl = max(0.0, min(1.06, v))
        return p_y0 + ph * (1.0 - cl / 1.06)

    for gv in [0.0, 0.25, 0.50, 0.75, 1.0]:
        yp = map_y_r2(gv)
        lines.append(f'<line x1="{cx0}" y1="{yp:.1f}" x2="{cx1}" y2="{yp:.1f}" stroke="#e2e8f0" stroke-width="0.9"/>')
        lines.append(f'<text x="{cx0 - 4}" y="{yp + 3:.1f}" text-anchor="end" font-family="DejaVu Sans, sans-serif" font-size="7.6" fill="#475569">{gv:.2f}</text>')

    p3 = {(r["regime"], r["encoder"]): r for r in MEAS["panel3_rows"]}
    c_bars = [
        ("Add", p3[("planted_additive_control", "mlp_varnorm")]["mean_test_r2_corr"], "#16a34a"),
        ("Torus", p3[("planted_torus_control", "ridge_spectral")]["mean_test_r2_corr"], "#0ea5e9"),
        ("E(Fp)", p3[("genuine_prime_order", "mlp_varnorm")]["mean_test_r2_corr"], "#dc2626"),
        ("Null", p3[("scrambled_group_null", "mlp_varnorm")]["mean_test_r2_corr"], "#64748b"),
    ]
    cgw = cw / len(c_bars)
    cbw = 22.0
    for ci, (lbl, val, col) in enumerate(c_bars):
        cx = cx0 + (ci + 0.5) * cgw
        yt = map_y_r2(val)
        bh = max(2.0, p_y1 - yt)
        lines.append(f'<rect x="{cx - cbw / 2:.1f}" y="{p_y1 - bh:.1f}" width="{cbw:.1f}" height="{bh:.1f}" fill="{col}" opacity="0.90" rx="1.2"/>')
        lines.append(f'<text x="{cx:.1f}" y="{p_y1 + 12}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="7.8" fill="#0f172a">{lbl}</text>')
        lines.append(f'<text x="{cx:.1f}" y="{p_y1 - bh - 3:.1f}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="7.2" fill="#334155">{val:.3f}</text>')

    # Legends
    leg_a = [("Cof-2 Pos Ctrl", "#16a34a"), ("Genuine E(Fp)", "#2563eb"), ("Perm Null", "#94a3b8")]
    lx = 28
    for lbl, col in leg_a:
        lines.append(f'<rect x="{lx}" y="276" width="8" height="7" fill="{col}" rx="1"/>')
        lines.append(f'<text x="{lx + 11}" y="283" font-family="DejaVu Sans, sans-serif" font-size="7.4" fill="#334155">{html.escape(lbl)}</text>')
        lx += 78

    leg_b = [("BSGS", "#16a34a"), ("Bernstein-Lange", "#0ea5e9"), ("Cold Rho", "#2563eb"), ("EXP-9f7772 Beam8", "#dc2626")]
    lx = 278
    for lbl, col in leg_b:
        lines.append(f'<rect x="{lx}" y="276" width="8" height="7" fill="{col}" rx="1"/>')
        lines.append(f'<text x="{lx + 11}" y="283" font-family="DejaVu Sans, sans-serif" font-size="7.4" fill="#334155">{html.escape(lbl)}</text>')
        lx += 72 if lbl == "BSGS" else (92 if "Beam8" in lbl else 82)

    lines.append('<text x="370" y="301" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="7.4" fill="#475569">All numbers [pcc:unverified]. Panel 1: 24 prime curves + 24 cof-2 controls; Panel 2: 48 fresh curves / 3,840 exact solves; Panel 3: 12 curves vs controls.</text>')
    lines.append("</svg>")
    SVG_OUT.write_text("\n".join(lines) + "\n", encoding="utf-8")


def inline_md(text: str) -> str:
    text = html.escape(text)
    text = re.sub(r"\*\*([^*]+)\*\*", r"<b>\1</b>", text)
    text = re.sub(r"`([^`]+)`", r"<font name='DejaVu' size='5.9'>\1</font>", text)
    return text


def render_pdf() -> None:
    pdfmetrics.registerFont(TTFont("DejaVu", "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf"))
    pdfmetrics.registerFontFamily("DejaVu", normal="DejaVu", bold="DejaVu", italic="DejaVu", boldItalic="DejaVu")

    styles = getSampleStyleSheet()
    base = ParagraphStyle("Base", parent=styles["BodyText"], fontName="DejaVu", fontSize=6.6, leading=8.6, spaceAfter=2.2, textColor=colors.HexColor("#172033"))
    h1 = ParagraphStyle("H1", parent=base, fontSize=10.5, leading=12.8, spaceBefore=1, spaceAfter=3.0, textColor=colors.HexColor("#0f172a"))
    h2 = ParagraphStyle("H2", parent=base, fontSize=8.4, leading=10.4, spaceBefore=4.0, spaceAfter=1.6, textColor=colors.HexColor("#123d68"))
    tc = ParagraphStyle("TC", parent=base, fontSize=4.7, leading=5.8, spaceAfter=0)

    page_w, page_h = A4
    margin = 8.5 * mm
    content_w = page_w - 2 * margin
    doc = BaseDocTemplate(str(PDF_OUT), pagesize=A4, leftMargin=margin, rightMargin=margin, topMargin=margin, bottomMargin=margin)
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
                story.append(Spacer(1, 2.8))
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
                tbl.setStyle(TableStyle([
                    ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#e2e8f0")),
                    ("GRID", (0, 0), (-1, -1), 0.3, colors.HexColor("#cbd5e1")),
                    ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
                    ("LEFTPADDING", (0, 0), (-1, -1), 1.3),
                    ("RIGHTPADDING", (0, 0), (-1, -1), 1.3),
                    ("TOPPADDING", (0, 0), (-1, -1), 1.1),
                    ("BOTTOMPADDING", (0, 0), (-1, -1), 1.1),
                ]))
                story.append(tbl)
                story.append(Spacer(1, 2.5))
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
