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
MD_PATH = ROOT / "REPORT.md"
SVG_PATH = ROOT / "REPORT.svg"
PDF_PATH = ROOT / "REPORT.pdf"


def generate_svg(meas: dict) -> None:
    bits_a = [13, 14, 15, 16, 17, 18, 19, 20]
    op_cells = meas["part_a_operating_cells"]
    scaling = {r["arm"]: r for r in meas["part_a_arm_scaling"]}

    def mean_mw_series(arm: str) -> list[float]:
        out = []
        for b in bits_a:
            sub = [c["m"] * c["w"] for c in op_cells if c["bits"] == b and c["arm"] == arm]
            out.append(sum(sub) / len(sub))
        return out

    mw_int = mean_mw_series("interval_x")
    mw_res = mean_mw_series("residue_x")
    mw_sha_ev = mean_mw_series("sha_x_even_diag")
    mw_sha_xy = mean_mw_series("sha_feistel_null")
    mw_sel = mean_mw_series("planted_selective_b0_posctrl")

    bits_b = [14, 16, 18, 20]
    c_rows = meas["part_b_ktree_benchmark"]["canonical_rows"]
    c_slopes = {r["solver"]: r for r in meas["part_b_ktree_benchmark"]["canonical_slopes"]}

    def mean_ops30_series(solver: str) -> list[float]:
        out = []
        for b in bits_b:
            sub = [r["mean_ops30"] for r in c_rows if r["bits"] == b and r["solver"] == solver]
            out.append(sum(sub) / len(sub))
        return out

    ops_ktree_int = mean_ops30_series("wagner_4tree_interval_x")
    ops_bsgs = mean_ops30_series("bsgs_plain")
    ops_rho = mean_ops30_series("cyclefree_pollard_rho_w16")
    ops_ktree_plant = mean_ops30_series("wagner_4tree_planted_dlog")

    w, h = 860, 316
    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">',
        '<rect width="100%" height="100%" fill="#f8fafc"/>',
        '<text x="430" y="19" font-family="DejaVu Sans, sans-serif" font-size="11.2" font-weight="bold" fill="#0f172a" text-anchor="middle">'
        'PRIME-O2-BUCKET-VARIANCE-KTREE-20261223: Exact 13..20b O2 Second Moment M*W &amp; 4-List Wagner k-Tree ECDLP Audit</text>',
    ]

    # Panel A: log10(M * W) vs bit-length (13..20b)
    lx0, lx1, ly0, ly1 = 56, 420, 44, 266
    lines.append(f'<rect x="{lx0}" y="{ly0}" width="{lx1-lx0}" height="{ly1-ly0}" fill="#ffffff" stroke="#cbd5e1" stroke-width="1"/>')
    lines.append(f'<text x="{(lx0+lx1)/2}" y="36" font-family="DejaVu Sans, sans-serif" font-size="9.1" font-weight="bold" fill="#1e3a8a" text-anchor="middle">A. Operating-Point Second Moment log10(M*W) at M = round(p^(1/3))</text>')

    def map_lx(b: float) -> float:
        return lx0 + (b - 12.7) / (20.3 - 12.7) * (lx1 - lx0)

    # log10(M*W) spans roughly -2.2 to +3.2
    ymin_a, ymax_a = -2.3, 3.3

    def map_ly(val: float) -> float:
        lv = max(min(math.log10(max(val, 1e-9)), ymax_a), ymin_a)
        return ly1 - ((lv - ymin_a) / (ymax_a - ymin_a)) * (ly1 - ly0)

    # Horizontal closure gate M*W = 1 (log10 = 0)
    y_zero = ly1 - ((0.0 - ymin_a) / (ymax_a - ymin_a)) * (ly1 - ly0)
    lines.append(f'<line x1="{lx0}" y1="{y_zero:.1f}" x2="{lx1}" y2="{y_zero:.1f}" stroke="#dc2626" stroke-width="1.1" stroke-dasharray="4,2"/>')
    lines.append(f'<text x="{lx1-5}" y="{y_zero-3:.1f}" font-family="DejaVu Sans, sans-serif" font-size="6.9" fill="#dc2626" text-anchor="end">M*W = 1 closure boundary (a_eff = 0.50)</text>')

    for ylog in [-2, -1, 0, 1, 2, 3]:
        yp = ly1 - ((ylog - ymin_a) / (ymax_a - ymin_a)) * (ly1 - ly0)
        lines.append(f'<line x1="{lx0}" y1="{yp:.1f}" x2="{lx1}" y2="{yp:.1f}" stroke="#e2e8f0" stroke-width="0.7"/>')
        lines.append(f'<text x="{lx0-5}" y="{yp+2.6:.1f}" font-family="DejaVu Sans, sans-serif" font-size="7.2" fill="#475569" text-anchor="end">10^{ylog}</text>')

    for bv in bits_a:
        xp = map_lx(bv)
        lines.append(f'<line x1="{xp:.1f}" y1="{ly0}" x2="{xp:.1f}" y2="{ly1}" stroke="#f1f5f9" stroke-width="0.7"/>')
        lines.append(f'<text x="{xp:.1f}" y="{ly1+12}" font-family="DejaVu Sans, sans-serif" font-size="7.2" fill="#475569" text-anchor="middle">{bv}b</text>')
    lines.append(f'<text x="{(lx0+lx1)/2}" y="{ly1+25}" font-family="DejaVu Sans, sans-serif" font-size="8.0" fill="#1e293b" text-anchor="middle">Prime Bit-Length (24 Curves, Exact N^2 64-bit NTT)</text>')

    a_int = scaling["interval_x"]["a_eff"]
    a_res = scaling["residue_x"]["a_eff"]
    a_sel = scaling["planted_selective_b0_posctrl"]["a_eff"]
    series_a = [
        (mw_sel, "#7c3aed", "3,0", f"planted_selective_b0 [LARGE-W ctrl] (a_eff={a_sel:+.2f} > 0.5)"),
        (mw_int, "#dc2626", "3,0", f"interval_x floor(Mx/p) (a_eff={a_int:+.2f} < 0.5, SMALL-W)"),
        (mw_res, "#ea580c", "4,2", f"residue_x x mod M (a_eff={a_res:+.2f} < 0.5, SMALL-W)"),
        (mw_sha_ev, "#0284c7", "2,2", "sha_x_even_diag [2(M-1)/N orbit floor]"),
        (mw_sha_xy, "#16a34a", "3,0", "sha_feistel_null [(M-1)/N (x,y) floor]"),
    ]
    for idx, (vals, col, dash, label) in enumerate(series_a):
        pts = " ".join(f"{map_lx(b):.1f},{map_ly(v):.1f}" for b, v in zip(bits_a, vals))
        dash_attr = "" if dash == "3,0" else f' stroke-dasharray="{dash}"'
        lines.append(f'<polyline fill="none" stroke="{col}" stroke-width="1.8"{dash_attr} points="{pts}"/>')
        for b, v in zip(bits_a, vals):
            lines.append(f'<circle cx="{map_lx(b):.1f}" cy="{map_ly(v):.1f}" r="2.1" fill="{col}"/>')
        ly_leg = ly0 + 13 + idx * 10.6
        lines.append(f'<rect x="{lx0+6}" y="{ly_leg-7.2}" width="248" height="10.0" fill="#ffffff" fill-opacity="0.88"/>')
        lines.append(f'<line x1="{lx0+8}" y1="{ly_leg-2}" x2="{lx0+21}" y2="{ly_leg-2}" stroke="{col}" stroke-width="1.8"{dash_attr}/>')
        lines.append(f'<text x="{lx0+25}" y="{ly_leg+0.5}" font-family="DejaVu Sans, sans-serif" font-size="6.8" fill="#0f172a">{html.escape(label)}</text>')

    # Panel B: End-to-End 4-List Wagner k-Tree vs W=16 Pollard Rho & BSGS (log10 ops30 vs 14..20b)
    rx0, rx1, ry0, ry1 = 474, 838, 44, 266
    lines.append(f'<rect x="{rx0}" y="{ry0}" width="{rx1-rx0}" height="{ry1-ry0}" fill="#ffffff" stroke="#cbd5e1" stroke-width="1"/>')
    lines.append(f'<text x="{(rx0+rx1)/2}" y="36" font-family="DejaVu Sans, sans-serif" font-size="9.1" font-weight="bold" fill="#1e3a8a" text-anchor="middle">B. End-to-End ECDLP Mean ops30 (48 Verified Solves/Prime)</text>')

    def map_rx(b: float) -> float:
        return rx0 + (b - 13.5) / (20.5 - 13.5) * (rx1 - rx0)

    ymin_b, ymax_b = 2.8, 7.3

    def map_ry(val: float) -> float:
        lv = max(min(math.log10(max(val, 1.0)), ymax_b), ymin_b)
        return ry1 - ((lv - ymin_b) / (ymax_b - ymin_b)) * (ry1 - ry0)

    for ylog in [3, 4, 5, 6, 7]:
        yp = ry1 - ((ylog - ymin_b) / (ymax_b - ymin_b)) * (ry1 - ry0)
        lines.append(f'<line x1="{rx0}" y1="{yp:.1f}" x2="{rx1}" y2="{yp:.1f}" stroke="#e2e8f0" stroke-width="0.7"/>')
        lines.append(f'<text x="{rx0-5}" y="{yp+2.6:.1f}" font-family="DejaVu Sans, sans-serif" font-size="7.2" fill="#475569" text-anchor="end">10^{ylog}</text>')

    for bv in bits_b:
        xp = map_rx(bv)
        lines.append(f'<line x1="{xp:.1f}" y1="{ry0}" x2="{xp:.1f}" y2="{ry1}" stroke="#f1f5f9" stroke-width="0.7"/>')
        lines.append(f'<text x="{xp:.1f}" y="{ry1+12}" font-family="DejaVu Sans, sans-serif" font-size="7.2" fill="#475569" text-anchor="middle">{bv}b</text>')
    lines.append(f'<text x="{(rx0+rx1)/2}" y="{ry1+25}" font-family="DejaVu Sans, sans-serif" font-size="8.0" fill="#1e293b" text-anchor="middle">Target Curve Bit-Length (100% Verified [k]G_0 == Q)</text>')

    sl_ki = c_slopes["wagner_4tree_interval_x"]
    sl_kp = c_slopes["wagner_4tree_planted_dlog"]
    sl_bs = c_slopes["bsgs_plain"]
    sl_rh = c_slopes["cyclefree_pollard_rho_w16"]

    series_b = [
        (ops_ktree_int, "#dc2626", "3,0", f"wagner_4tree_interval_x (slope={sl_ki['ops30_slope']:.3f}, {sl_ki['ratio_vs_rho_20b']:.0f}x rho @20b)"),
        (ops_bsgs, "#64748b", "4,2", f"bsgs_plain batched (slope={sl_bs['ops30_slope']:.3f})"),
        (ops_rho, "#16a34a", "3,0", f"W=16 cyclefree_pollard_rho (slope={sl_rh['ops30_slope']:.3f}, 1.00x)"),
        (ops_ktree_plant, "#0284c7", "3,0", f"wagner_4tree_planted_dlog (slope={sl_kp['ops30_slope']:.3f}, {sl_kp['ratio_vs_rho_20b']:.2f}x rho @20b)"),
    ]
    for idx, (vals, col, dash, label) in enumerate(series_b):
        pts = " ".join(f"{map_rx(b):.1f},{map_ry(v):.1f}" for b, v in zip(bits_b, vals))
        dash_attr = "" if dash == "3,0" else f' stroke-dasharray="{dash}"'
        lines.append(f'<polyline fill="none" stroke="{col}" stroke-width="1.9"{dash_attr} points="{pts}"/>')
        for b, v in zip(bits_b, vals):
            lines.append(f'<circle cx="{map_rx(b):.1f}" cy="{map_ry(v):.1f}" r="2.5" fill="{col}"/>')
        ly_leg = ry0 + 30 + idx * 10.8
        lines.append(f'<rect x="{rx0+6}" y="{ly_leg-7.2}" width="265" height="10.0" fill="#ffffff" fill-opacity="0.88"/>')
        lines.append(f'<line x1="{rx0+8}" y1="{ly_leg-2}" x2="{rx0+21}" y2="{ly_leg-2}" stroke="{col}" stroke-width="1.9"{dash_attr}/>')
        lines.append(f'<text x="{rx0+25}" y="{ly_leg+0.5}" font-family="DejaVu Sans, sans-serif" font-size="6.8" fill="#0f172a">{html.escape(label)}</text>')

    # Stage-0 calibration badge at top of Panel B
    s0_arms = {r["arm"]: r for r in meas["stage0_fixture"]["arms"]}
    s0_i = s0_arms["interval_x"]
    s0_s = s0_arms["sha256_str_x"]
    lines.append(f'<rect x="{rx0+6}" y="{ry0+5}" width="350" height="16" rx="2.5" fill="#f0fdf4" stroke="#86efac" stroke-width="0.7"/>')
    lines.append(
        f'<text x="{rx0+11}" y="{ry0+15.5}" font-family="DejaVu Sans, sans-serif" font-size="6.7" font-weight="bold" fill="#15803d">'
        f'Stage-0 H-ECDLP-2ade73 (p=65539,M=40): M*delta={s0_i["m_delta_max"]:.5f}, G={s0_i["g"]:.5f}, SHA={s0_s["g"]:.5f} (PASS)</text>'
    )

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
        "Base", parent=styles["BodyText"], fontName="DejaVu", fontSize=6.7, leading=8.6,
        spaceAfter=2.2, textColor=colors.HexColor("#172033"),
    )
    h1 = ParagraphStyle(
        "H1", parent=base, fontName="DejaVu", fontSize=10.8, leading=13.2,
        spaceBefore=1, spaceAfter=3.2, keepWithNext=True, textColor=colors.HexColor("#0f172a"),
    )
    h2 = ParagraphStyle(
        "H2", parent=base, fontName="DejaVu", fontSize=8.6, leading=10.8,
        spaceBefore=4.2, spaceAfter=2.0, keepWithNext=True, textColor=colors.HexColor("#123d68"),
    )
    small = ParagraphStyle("Small", parent=base, fontSize=5.2, leading=6.5, spaceAfter=1.0)
    caption = ParagraphStyle(
        "Caption", parent=small, alignment=TA_CENTER, textColor=colors.HexColor("#475569"),
        spaceBefore=1.2, spaceAfter=2.8,
    )

    def fmt_inline(text: str) -> str:
        t = html.escape(text.strip())
        t = re.sub(r"\*\*(.+?)\*\*", r"<b>\1</b>", t)
        t = re.sub(r"`([^`]+)`", r"\1", t)
        t = re.sub(r"\[([^\]]+)\]\([^)]+\)", r"\1", t)
        return t

    md_lines = MD_PATH.read_text(encoding="utf-8").splitlines()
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
                        "Figure: Exact 13..20-bit operating-point relative bucket variance M*W across filter arms (Panel A) and end-to-end 4-list Wagner k-tree ECDLP mean ops30 vs W=16 Pollard rho and BSGS across 14..20 bits (Panel B) [pcc:unverified].",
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
                col_widths = [content_w / ncols] * ncols
                tbl = Table(rows, colWidths=col_widths, repeatRows=1)
                tbl.setStyle(
                    TableStyle(
                        [
                            ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#e2e8f0")),
                            ("GRID", (0, 0), (-1, -1), 0.35, colors.HexColor("#cbd5e1")),
                            ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
                            ("LEFTPADDING", (0, 0), (-1, -1), 2.0),
                            ("RIGHTPADDING", (0, 0), (-1, -1), 2.0),
                            ("TOPPADDING", (0, 0), (-1, -1), 1.2),
                            ("BOTTOMPADDING", (0, 0), (-1, -1), 1.2),
                        ]
                    )
                )
                story.append(tbl)
                story.append(Spacer(1, 2.0))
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
    md_sz = MD_PATH.stat().st_size
    svg_sz = SVG_PATH.stat().st_size
    pdf_sz = PDF_PATH.stat().st_size
    print(f"Sizes: REPORT.md={md_sz} B, REPORT.svg={svg_sz} B, REPORT.pdf={pdf_sz} B")
    assert md_sz < 65536, f"REPORT.md >= 64 KiB: {md_sz}"
    assert svg_sz < 65536, f"REPORT.svg >= 64 KiB: {svg_sz}"
    assert pdf_sz < 65536, f"REPORT.pdf >= 64 KiB: {pdf_sz}"


def main() -> None:
    meas = json.loads(MEAS_PATH.read_text(encoding="utf-8"))
    generate_svg(meas)
    render_pdf()


if __name__ == "__main__":
    main()
