#!/usr/bin/env python3
"""Render REPORT.svg and REPORT.pdf (< 64 KiB) from results/measurements.json and REPORT.md.

Document-generation glue only: performs zero curve arithmetic, research
measurement, or claim validation. Requires reportlab and svglib.
"""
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
DATA = json.loads((ROOT / "results" / "measurements.json").read_text(encoding="utf-8"))
OUT_SVG = ROOT / "REPORT.svg"
OUT_PDF = ROOT / "REPORT.pdf"


def get_pooled(curve: str, arm: str) -> dict:
    for row in DATA["pooled"]:
        if row["curve"] == curve and row["arm"] == arm:
            return row
    raise KeyError((curve, arm))


def get_slope(arm: str) -> dict:
    for row in DATA["scaling_slopes"]:
        if row["arm"] == arm:
            return row
    raise KeyError(arm)


def build_svg() -> None:
    w, h = 760, 320
    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">',
        '<rect width="100%" height="100%" fill="#ffffff"/>',
        '<text x="380" y="21" font-family="DejaVu Sans, sans-serif" font-size="12.5" font-weight="bold" text-anchor="middle" fill="#0f172a">SAME-FIELD-FP-PRYM-GLUING-20261222: Same-Field g=2 HLP &amp; g=3 Ciani Diem vs m=5 IC &amp; Rho</text>',
    ]

    # Left panel: log10(mean_ops30) vs prime bits (13..19)
    lx0, ly0, lw, lh = 56, 48, 315, 212
    parts.append(f'<rect x="{lx0}" y="{ly0}" width="{lw}" height="{lh}" fill="#f8fafc" stroke="#cbd5e1"/>')
    parts.append(f'<text x="{lx0 + lw/2}" y="{ly0 - 8}" font-family="DejaVu Sans, sans-serif" font-size="10" font-weight="bold" text-anchor="middle" fill="#123d68">Cold log10(ops30) Scaling Over Same-Field F_p</text>')

    curves = [("c13", 13), ("c15", 15), ("c17", 17), ("c19", 19)]
    arms_cfg = [
        ("hlp_g2_prym", "#dc2626", "g=2 HLP (2,2)"),
        ("ciani_g3_diem", "#d97706", "g=3 Ciani Diem"),
        ("ec_m5_ic", "#0284c7", "E(F_p) m=5 IC"),
        ("cyclefree_pollard_rho", "#059669", "Pollard rho W=16"),
    ]

    all_log_ops = [
        math.log10(get_pooled(cv, arm)["mean_ops30"])
        for cv, _ in curves
        for arm, _, _ in arms_cfg
    ]
    ymin = math.floor(min(all_log_ops) * 2) / 2.0
    ymax = math.ceil(max(all_log_ops) * 2) / 2.0 + 0.3

    x_map = lambda bits: lx0 + 26 + (bits - 13) / 6.0 * (lw - 56)
    y_map = lambda lval: ly0 + lh - 18 - (lval - ymin) / (ymax - ymin) * (lh - 34)

    yt = math.ceil(ymin)
    while yt <= ymax:
        yy = y_map(yt)
        parts.append(f'<line x1="{lx0}" y1="{yy:.1f}" x2="{lx0+lw}" y2="{yy:.1f}" stroke="#e2e8f0" stroke-width="0.8"/>')
        parts.append(f'<text x="{lx0-6}" y="{yy+3:.1f}" font-family="DejaVu Sans, sans-serif" font-size="8.2" text-anchor="end" fill="#475569">10^{int(yt)}</text>')
        yt += 1

    for cv, bits in curves:
        xx = x_map(bits)
        parts.append(f'<text x="{xx:.1f}" y="{ly0+lh+13}" font-family="DejaVu Sans, sans-serif" font-size="8.2" text-anchor="middle" fill="#475569">{bits}b</text>')
    parts.append(f'<text x="{lx0+lw/2}" y="{ly0+lh+27}" font-family="DejaVu Sans, sans-serif" font-size="8.8" text-anchor="middle" fill="#334155">Prime field F_p bit-length (n = 1)</text>')

    for idx, (arm, col, lbl) in enumerate(arms_cfg):
        pts = []
        sl = get_slope(arm)["local_slope_17_19"]
        for cv, bits in curves:
            lv = math.log10(get_pooled(cv, arm)["mean_ops30"])
            px, py = x_map(bits), y_map(lv)
            pts.append(f"{px:.1f},{py:.1f}")
            parts.append(f'<circle cx="{px:.1f}" cy="{py:.1f}" r="3.4" fill="{col}"/>')
        parts.append(f'<polyline fill="none" stroke="{col}" stroke-width="2" points="{" ".join(pts)}"/>')
        ly_leg = ly0 + 14 + idx * 13
        parts.append(f'<line x1="{lx0+10}" y1="{ly_leg-3}" x2="{lx0+24}" y2="{ly_leg-3}" stroke="{col}" stroke-width="2"/>')
        parts.append(f'<text x="{lx0+28}" y="{ly_leg}" font-family="DejaVu Sans, sans-serif" font-size="7.8" fill="{col}">{lbl} (s17-19={sl:.2f})</text>')

    # Right panel: pi_* surviving rank ratio (Involutive 0% vs Asymmetric 100%) + smoothness decay
    rx0, ry0, rw, rh = 418, 48, 318, 212
    parts.append(f'<rect x="{rx0}" y="{ry0}" width="{rw}" height="{rh}" fill="#f8fafc" stroke="#cbd5e1"/>')
    parts.append(f'<text x="{rx0 + rw/2}" y="{ry0 - 8}" font-family="DejaVu Sans, sans-serif" font-size="10" font-weight="bold" text-anchor="middle" fill="#123d68">pi_* Surviving Rank &amp; log10(Smoothness Prob)</text>')

    # Plot log10(empirical_smooth_prob) for g=2 HLP and g=3 Ciani Diem
    sm_vals = [
        math.log10(get_pooled(cv, arm)["empirical_smooth_prob"])
        for cv, _ in curves
        for arm in ("hlp_g2_prym", "ciani_g3_diem")
    ]
    sy_min = math.floor(min(sm_vals) * 2) / 2.0 - 0.2
    sy_max = math.ceil(max(sm_vals) * 2) / 2.0 + 0.3
    rx_map = lambda bits: rx0 + 28 + (bits - 13) / 6.0 * (rw - 58)
    ry_map = lambda lval: ry0 + rh - 18 - (lval - sy_min) / (sy_max - sy_min) * (rh - 34)

    syt = math.ceil(sy_min)
    while syt <= sy_max:
        yy = ry_map(syt)
        parts.append(f'<line x1="{rx0}" y1="{yy:.1f}" x2="{rx0+rw}" y2="{yy:.1f}" stroke="#e2e8f0" stroke-width="0.8"/>')
        parts.append(f'<text x="{rx0-5}" y="{yy+3:.1f}" font-family="DejaVu Sans, sans-serif" font-size="8.2" text-anchor="end" fill="#475569">10^{int(syt)}</text>')
        syt += 1

    for cv, bits in curves:
        xx = rx_map(bits)
        parts.append(f'<text x="{xx:.1f}" y="{ry0+lh+13}" font-family="DejaVu Sans, sans-serif" font-size="8.2" text-anchor="middle" fill="#475569">{bits}b</text>')
    parts.append(f'<text x="{rx0+rw/2}" y="{ry0+rh+27}" font-family="DejaVu Sans, sans-serif" font-size="8.8" text-anchor="middle" fill="#334155">Prime field F_p bit-length (p_smooth ~ k^2/p^2)</text>')

    for idx, (arm, col, lbl) in enumerate([
        ("hlp_g2_prym", "#dc2626", "g=2 HLP p_smooth"),
        ("ciani_g3_diem", "#d97706", "g=3 Ciani p_smooth"),
    ]):
        pts = []
        for cv, bits in curves:
            lv = math.log10(get_pooled(cv, arm)["empirical_smooth_prob"])
            px, py = rx_map(bits), ry_map(lv)
            pts.append(f"{px:.1f},{py:.1f}")
            parts.append(f'<circle cx="{px:.1f}" cy="{py:.1f}" r="3.4" fill="{col}"/>')
        parts.append(f'<polyline fill="none" stroke="{col}" stroke-width="2" points="{" ".join(pts)}"/>')
        ly_leg = ry0 + 15 + idx * 14
        parts.append(f'<line x1="{rx0+12}" y1="{ly_leg-3}" x2="{rx0+26}" y2="{ly_leg-3}" stroke="{col}" stroke-width="2"/>')
        parts.append(f'<text x="{rx0+30}" y="{ly_leg}" font-family="DejaVu Sans, sans-serif" font-size="7.8" fill="{col}">{lbl}</text>')

    # Callout box inside right panel summarizing pi_* symmetry rank panel
    panels = DATA["symmetry_collapse_panel"]
    ranks_str = ", ".join(f"{p['asym_surviving_rank']}/{p['fb_k']}" for p in panels)
    parts.append(f'<rect x="{rx0+12}" y="{ry0+46}" width="{rw-24}" height="32" rx="3" fill="#eff6ff" stroke="#93c5fd"/>')
    parts.append(f'<text x="{rx0+18}" y="{ry0+59}" font-family="DejaVu Sans, sans-serif" font-size="7.5" font-weight="bold" fill="#1e3a8a">pi_* Rank (Involutive vs Asymmetric Secants):</text>')
    parts.append(f'<text x="{rx0+18}" y="{ry0+72}" font-family="DejaVu Sans, sans-serif" font-size="7.4" fill="#1e40af">Sym = 0/fb_k on all 4 primes; Asym = {ranks_str} (100%)</text>')

    parts.append('<text x="380" y="307" font-family="DejaVu Sans, sans-serif" font-size="7.8" text-anchor="middle" fill="#64748b">Pooled Stream A + A\' (192/192 exact [x]G==Q). Falsifier NOT triggered: same-field g=2,3 suffer Theta(k^2/p^2) quadratic smoothness [pcc:unverified].</text>')
    parts.append("</svg>")
    OUT_SVG.write_text("\n".join(parts), encoding="utf-8")


def inline(text: str) -> str:
    text = text.strip()
    text = html.escape(text, quote=False)
    codes: list[str] = []

    def stash(m: re.Match) -> str:
        codes.append(f'<font face="DejaVu" color="#7c2d12">{m.group(1)}</font>')
        return f"\x00CODE{len(codes)-1}\x00"

    text = re.sub(r"`([^`]+)`", stash, text)
    text = re.sub(r"\*\*(.+?)\*\*", r"<b>\1</b>", text)
    text = re.sub(r"(?<!\*)\*([^*]+)\*(?!\*)", r"<i>\1</i>", text)
    for i, c in enumerate(codes):
        text = text.replace(f"\x00CODE{i}\x00", c)
    return text


def _unify_drawing_fonts(node) -> None:
    if hasattr(node, "fontName"):
        node.fontName = "DejaVu"
    for child in getattr(node, "contents", []) or []:
        _unify_drawing_fonts(child)


def build_pdf() -> None:
    page_w, page_h = A4
    margin = 12 * mm
    content_w = page_w - 2 * margin
    pdfmetrics.registerFont(TTFont("DejaVu", "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf"))
    pdfmetrics.registerFontFamily("DejaVu", normal="DejaVu", bold="DejaVu", italic="DejaVu", boldItalic="DejaVu")

    styles = getSampleStyleSheet()
    base = ParagraphStyle("Base", parent=styles["BodyText"], fontName="DejaVu", fontSize=7.2, leading=9.6, spaceAfter=2.8, textColor=colors.HexColor("#172033"))
    h1 = ParagraphStyle("H1", parent=base, fontSize=12.8, leading=15.5, spaceBefore=2, spaceAfter=4, textColor=colors.HexColor("#0f172a"))
    h2 = ParagraphStyle("H2", parent=base, fontSize=9.6, leading=12.0, spaceBefore=5, spaceAfter=2.5, textColor=colors.HexColor("#123d68"))
    cell_st = ParagraphStyle("Cell", parent=base, fontSize=5.6, leading=6.9, spaceAfter=0)
    caption = ParagraphStyle("Cap", parent=base, fontSize=6.4, leading=8.0, alignment=TA_CENTER, textColor=colors.HexColor("#475569"), spaceAfter=3)

    story = []
    md_lines = (ROOT / "REPORT.md").read_text(encoding="utf-8").splitlines()
    in_table = False
    table_rows: list[list[str]] = []
    svg_inserted = False

    def flush_table() -> None:
        nonlocal table_rows
        if not table_rows:
            return
        parsed = [[Paragraph(inline(c), cell_st) for c in row] for row in table_rows]
        ncols = len(parsed[0])
        col_w = [content_w / ncols] * ncols
        t = Table(parsed, colWidths=col_w, repeatRows=1)
        t.setStyle(TableStyle([
            ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#e2e8f0")),
            ("GRID", (0, 0), (-1, -1), 0.35, colors.HexColor("#cbd5e1")),
            ("VALIGN", (0, 0), (-1, -1), "TOP"),
            ("LEFTPADDING", (0, 0), (-1, -1), 2.2),
            ("RIGHTPADDING", (0, 0), (-1, -1), 2.2),
            ("TOPPADDING", (0, 0), (-1, -1), 1.8),
            ("BOTTOMPADDING", (0, 0), (-1, -1), 1.8),
        ]))
        story.append(t)
        story.append(Spacer(1, 2.5))
        table_rows = []

    for line in md_lines:
        s = line.strip()
        if s.startswith("|") and s.endswith("|"):
            cells = [c.strip() for c in s.strip("|").split("|")]
            if all(set(c) <= set("-: ") for c in cells):
                continue
            in_table = True
            table_rows.append(cells)
            continue
        if in_table:
            flush_table()
            in_table = False
        if not s:
            continue
        if s.startswith("# "):
            story.append(Paragraph(inline(s[2:]), h1))
        elif s.startswith("## "):
            if not svg_inserted and s.startswith("## 2."):
                drw = svg2rlg(str(OUT_SVG))
                _unify_drawing_fonts(drw)
                scale = content_w / drw.width
                drw.width *= scale
                drw.height *= scale
                drw.scale(scale, scale)
                story.append(drw)
                story.append(Paragraph("Figure 1. Same-field F_p cold ops30 scaling, quadratic smoothness decay, and pi_* surviving rank (13-19 bits) [pcc:unverified].", caption))
                svg_inserted = True
            story.append(Paragraph(inline(s[3:]), h2))
        elif s.startswith("- ") or s.startswith("* "):
            story.append(Paragraph("• " + inline(s[2:]), base))
        else:
            story.append(Paragraph(inline(s), base))
    if in_table:
        flush_table()

    doc = BaseDocTemplate(
        str(OUT_PDF),
        pagesize=A4,
        pageCompression=1,
        leftMargin=margin,
        rightMargin=margin,
        topMargin=margin,
        bottomMargin=margin,
        title="SAME-FIELD-FP-PRYM-GLUING-20261222",
    )
    doc.addPageTemplates([PageTemplate(id="main", frames=[Frame(margin, margin, content_w, page_h - 2 * margin, id="f")])])
    doc.build(story)


if __name__ == "__main__":
    build_svg()
    build_pdf()
    print(f"REPORT.svg: {OUT_SVG.stat().st_size} bytes")
    print(f"REPORT.pdf: {OUT_PDF.stat().st_size} bytes")
