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
        '<text x="380" y="21" font-family="DejaVu Sans, sans-serif" font-size="12.0" font-weight="bold" text-anchor="middle" fill="#0f172a">JOINT-PAIR-MUMFORD-PROJECTION-20261222 (LEAD-EXO-split-jacobian-projection): Glued E x E / E x E^d &amp; Joint Mumford</text>',
    ]

    # Left panel: Cold log10(ops30) scaling across 16, 18, 19, 20 bits + planted g=2 Cantor control
    lx0, ly0, lw, lh = 56, 48, 322, 212
    parts.append(f'<rect x="{lx0}" y="{ly0}" width="{lw}" height="{lh}" fill="#f8fafc" stroke="#cbd5e1"/>')
    parts.append(f'<text x="{lx0 + lw/2}" y="{ly0 - 8}" font-family="DejaVu Sans, sans-serif" font-size="9.8" font-weight="bold" text-anchor="middle" fill="#123d68">Cold log10(ops30): Glued g=2 vs Planted g=2 &amp; Baselines</text>')

    curves = [("c16", 16), ("c18", 18), ("c19", 19), ("c20", 20)]
    arms_cfg = [
        ("twist_glued_g2", "#d97706", "E x E^d twist-glued"),
        ("self_glued_g2", "#dc2626", "E x E self-glued (dual)"),
        ("ec_m5_ic", "#0284c7", "E(F_p) m=5 MITM IC"),
        ("cyclefree_pollard_rho", "#059669", "Pollard rho W=16"),
    ]

    ctrl_pts = []
    for jb, lbl in [(16, "g2_ctrl_16b"), (18, "g2_ctrl_18b"), (20, "g2_ctrl_20b")]:
        rows = [c for c in DATA["planted_g2_control_cells"] if c["label"] == lbl]
        m_ops = sum(r["mean_ops30"] for r in rows) / len(rows)
        ctrl_pts.append((jb, m_ops))

    all_log_ops = [
        math.log10(get_pooled(cv, arm)["mean_ops30"])
        for cv, _ in curves
        for arm, _, _ in arms_cfg
    ] + [math.log10(v) for _, v in ctrl_pts]
    ymin = math.floor(min(all_log_ops) * 2) / 2.0
    ymax = math.ceil(max(all_log_ops) * 2) / 2.0 + 0.4

    x_map = lambda bits: lx0 + 26 + (bits - 16) / 4.0 * (lw - 52)
    y_map = lambda lval: ly0 + lh - 18 - (lval - ymin) / (ymax - ymin) * (lh - 34)

    yt = math.ceil(ymin)
    while yt <= ymax:
        yy = y_map(yt)
        parts.append(f'<line x1="{lx0}" y1="{yy:.1f}" x2="{lx0+lw}" y2="{yy:.1f}" stroke="#e2e8f0" stroke-width="0.8"/>')
        parts.append(f'<text x="{lx0-6}" y="{yy+3:.1f}" font-family="DejaVu Sans, sans-serif" font-size="8.0" text-anchor="end" fill="#475569">10^{int(yt)}</text>')
        yt += 1

    for _, bits in curves:
        xx = x_map(bits)
        parts.append(f'<text x="{xx:.1f}" y="{ly0+lh+13}" font-family="DejaVu Sans, sans-serif" font-size="8.2" text-anchor="middle" fill="#475569">{bits}b</text>')
    parts.append(f'<text x="{lx0+lw/2}" y="{ly0+lh+27}" font-family="DejaVu Sans, sans-serif" font-size="8.6" text-anchor="middle" fill="#334155">Subgroup / Jacobian bit-length (16-20 bits)</text>')

    for idx, (arm, col, lbl) in enumerate(arms_cfg):
        pts = []
        sl = get_slope(arm)["ols_slope_16_20"]
        for cv, bits in curves:
            lv = math.log10(get_pooled(cv, arm)["mean_ops30"])
            px, py = x_map(bits), y_map(lv)
            pts.append(f"{px:.1f},{py:.1f}")
            parts.append(f'<circle cx="{px:.1f}" cy="{py:.1f}" r="3.3" fill="{col}"/>')
        parts.append(f'<polyline fill="none" stroke="{col}" stroke-width="2" points="{" ".join(pts)}"/>')
        ly_leg = ly0 + 13 + idx * 12.5
        parts.append(f'<line x1="{lx0+8}" y1="{ly_leg-3}" x2="{lx0+22}" y2="{ly_leg-3}" stroke="{col}" stroke-width="2"/>')
        parts.append(f'<text x="{lx0+26}" y="{ly_leg}" font-family="DejaVu Sans, sans-serif" font-size="7.5" fill="{col}">{lbl} (OLS={sl:.2f})</text>')

    # Dashed planted genus-2 Cantor control line
    c_poly = []
    for jb, m_ops in ctrl_pts:
        px, py = x_map(jb), y_map(math.log10(m_ops))
        c_poly.append(f"{px:.1f},{py:.1f}")
        parts.append(f'<rect x="{px-3:.1f}" y="{py-3:.1f}" width="6" height="6" fill="#7c3aed"/>')
    parts.append(f'<polyline fill="none" stroke="#7c3aed" stroke-width="1.8" stroke-dasharray="4,3" points="{" ".join(c_poly)}"/>')
    ly_leg = ly0 + 13 + 4 * 12.5
    parts.append(f'<line x1="{lx0+8}" y1="{ly_leg-3}" x2="{lx0+22}" y2="{ly_leg-3}" stroke="#7c3aed" stroke-width="1.8" stroke-dasharray="4,3"/>')
    parts.append(f'<text x="{lx0+26}" y="{ly_leg}" font-family="DejaVu Sans, sans-serif" font-size="7.5" fill="#7c3aed">Planted Jac(C/F_q) Cantor ctrl (24/24)</text>')

    # Right panel: Non-isogenous joint-pair Mumford max |z| sigma vs 3.0 sigma falsifier + p_smooth decay
    rx0, ry0, rw, rh = 422, 48, 314, 212
    parts.append(f'<rect x="{rx0}" y="{ry0}" width="{rw}" height="{rh}" fill="#f8fafc" stroke="#cbd5e1"/>')
    parts.append(f'<text x="{rx0 + rw/2}" y="{ry0 - 8}" font-family="DejaVu Sans, sans-serif" font-size="9.8" font-weight="bold" text-anchor="middle" fill="#123d68">Joint-Pair Cantor |z| (&lt; 3.0s) &amp; Smoothness Decay</text>')

    # Plot log10(empirical_smooth_prob) on right panel
    sm_vals = [
        math.log10(get_pooled(cv, arm)["empirical_smooth_prob"])
        for cv, _ in curves
        for arm in ("self_glued_g2", "twist_glued_g2")
    ]
    sy_min = math.floor(min(sm_vals) * 2) / 2.0 - 0.2
    sy_max = math.ceil(max(sm_vals) * 2) / 2.0 + 0.7
    rx_map = lambda bits: rx0 + 26 + (bits - 16) / 4.0 * (rw - 52)
    ry_map = lambda lval: ry0 + rh - 18 - (lval - sy_min) / (sy_max - sy_min) * (rh - 34)

    syt = math.ceil(sy_min)
    while syt <= sy_max:
        yy = ry_map(syt)
        parts.append(f'<line x1="{rx0}" y1="{yy:.1f}" x2="{rx0+rw}" y2="{yy:.1f}" stroke="#e2e8f0" stroke-width="0.8"/>')
        parts.append(f'<text x="{rx0-5}" y="{yy+3:.1f}" font-family="DejaVu Sans, sans-serif" font-size="8.0" text-anchor="end" fill="#475569">10^{int(syt)}</text>')
        syt += 1

    for _, bits in curves:
        xx = rx_map(bits)
        parts.append(f'<text x="{xx:.1f}" y="{ry0+rh+13}" font-family="DejaVu Sans, sans-serif" font-size="8.2" text-anchor="middle" fill="#475569">{bits}b</text>')
    parts.append(f'<text x="{rx0+rw/2}" y="{ry0+rh+27}" font-family="DejaVu Sans, sans-serif" font-size="8.6" text-anchor="middle" fill="#334155">Prime field F_p bit-length (p_smooth = Theta(k^2/p^2))</text>')

    for idx, (arm, col, lbl) in enumerate([
        ("self_glued_g2", "#dc2626", "E x E self-glued p_smooth (19.9x drop)"),
        ("twist_glued_g2", "#d97706", "E x E^d twist-glued p_smooth (16.2x drop)"),
    ]):
        pts = []
        for cv, bits in curves:
            lv = math.log10(get_pooled(cv, arm)["empirical_smooth_prob"])
            px, py = rx_map(bits), ry_map(lv)
            pts.append(f"{px:.1f},{py:.1f}")
            parts.append(f'<circle cx="{px:.1f}" cy="{py:.1f}" r="3.3" fill="{col}"/>')
        parts.append(f'<polyline fill="none" stroke="{col}" stroke-width="2" points="{" ".join(pts)}"/>')
        ly_leg = ry0 + 14 + idx * 13
        parts.append(f'<line x1="{rx0+10}" y1="{ly_leg-3}" x2="{rx0+24}" y2="{ly_leg-3}" stroke="{col}" stroke-width="2"/>')
        parts.append(f'<text x="{rx0+28}" y="{ly_leg}" font-family="DejaVu Sans, sans-serif" font-size="7.5" fill="{col}">{lbl}</text>')

    ns = DATA["noniso_summary"]
    parts.append(f'<rect x="{rx0+10}" y="{ry0+43}" width="{rw-20}" height="44" rx="3" fill="#eff6ff" stroke="#93c5fd"/>')
    parts.append(f'<text x="{rx0+16}" y="{ry0+56}" font-family="DejaVu Sans, sans-serif" font-size="7.4" font-weight="bold" fill="#1e3a8a">Non-Isogenous Joint-Pair Mumford (C_GQ &amp; C_aux):</text>')
    parts.append(f'<text x="{rx0+16}" y="{ry0+69}" font-family="DejaVu Sans, sans-serif" font-size="7.3" fill="#1e40af">Hom matches: 0/{ns["total_hom_probes"]}; E-rels: {ns["total_surviving_ec_relations"]}/256</text>')
    parts.append(f'<text x="{rx0+16}" y="{ry0+81}" font-family="DejaVu Sans, sans-serif" font-size="7.3" fill="#1e40af">Max |z| = {ns["max_noniso_corr_sigma"]:.2f} sigma (&lt;= 3.0s); Mean excess MI = +0.006b</text>')

    parts.append('<text x="380" y="307" font-family="DejaVu Sans, sans-serif" font-size="7.6" text-anchor="middle" fill="#64748b">152/152 verified blind solves (128 E(F_p) + 24 planted Jac(C)) in 60.51s; falsifier NOT triggered (c20 self_glued = 1172.8x rho, twist = 1665.6x rho) [pcc:unverified]</text>')
    parts.append("</svg>\n")
    OUT_SVG.write_text("\n".join(parts), encoding="utf-8")


def _unify_drawing_fonts(node) -> None:
    if hasattr(node, "fontName"):
        node.fontName = "DejaVu"
    for child in getattr(node, "contents", []) or []:
        _unify_drawing_fonts(child)


def inline(md_text: str) -> str:
    esc = html.escape(md_text)
    esc = re.sub(r"\*\*(.+?)\*\*", r"<b>\1</b>", esc)
    esc = re.sub(r"`([^`]+)`", r"<font face='DejaVu'>\1</font>", esc)
    return esc


def build_pdf() -> None:
    pdfmetrics.registerFont(TTFont("DejaVu", "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf"))
    pdfmetrics.registerFontFamily(
        "DejaVu", normal="DejaVu", bold="DejaVu", italic="DejaVu", boldItalic="DejaVu"
    )
    page_w, page_h = A4
    margin = 11 * mm
    content_w = page_w - 2 * margin

    styles = getSampleStyleSheet()
    base = ParagraphStyle(
        "Base",
        parent=styles["BodyText"],
        fontName="DejaVu",
        fontSize=7.0,
        leading=9.2,
        spaceAfter=2.6,
        textColor=colors.HexColor("#172033"),
    )
    h1 = ParagraphStyle(
        "H1",
        parent=base,
        fontSize=12.2,
        leading=14.8,
        spaceBefore=2,
        spaceAfter=4,
        textColor=colors.HexColor("#0f172a"),
    )
    h2 = ParagraphStyle(
        "H2",
        parent=base,
        fontSize=9.2,
        leading=11.4,
        spaceBefore=4.5,
        spaceAfter=2.2,
        textColor=colors.HexColor("#123d68"),
    )
    cell_st = ParagraphStyle("Cell", parent=base, fontSize=5.3, leading=6.5, spaceAfter=0)
    caption = ParagraphStyle(
        "Cap",
        parent=base,
        fontSize=6.2,
        leading=7.8,
        alignment=TA_CENTER,
        textColor=colors.HexColor("#475569"),
        spaceAfter=3,
    )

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
        t.setStyle(
            TableStyle(
                [
                    ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#e2e8f0")),
                    ("GRID", (0, 0), (-1, -1), 0.35, colors.HexColor("#cbd5e1")),
                    ("VALIGN", (0, 0), (-1, -1), "TOP"),
                    ("LEFTPADDING", (0, 0), (-1, -1), 2.0),
                    ("RIGHTPADDING", (0, 0), (-1, -1), 2.0),
                    ("TOPPADDING", (0, 0), (-1, -1), 1.6),
                    ("BOTTOMPADDING", (0, 0), (-1, -1), 1.6),
                ]
            )
        )
        story.append(t)
        story.append(Spacer(1, 2.2))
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
                story.append(
                    Paragraph(
                        "Figure 1. Cold ops30 scaling (self/twist-glued g=2 vs planted g=2 Cantor control and baselines), quadratic smoothness decay, and joint-pair Cantor correlation/MI (16-20 bits) [pcc:unverified].",
                        caption,
                    )
                )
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
        title="JOINT-PAIR-MUMFORD-PROJECTION-20261222",
    )
    doc.addPageTemplates(
        [PageTemplate(id="main", frames=[Frame(margin, margin, content_w, page_h - 2 * margin, id="f")])]
    )
    doc.build(story)


if __name__ == "__main__":
    build_svg()
    build_pdf()
    print(f"REPORT.svg: {OUT_SVG.stat().st_size} bytes")
    print(f"REPORT.pdf: {OUT_PDF.stat().st_size} bytes")
