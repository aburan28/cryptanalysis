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
    rungs = meas["panel1_rung_summary"]
    deployed = meas["panel3_deployed_curves"]

    w, h = 860, 315
    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">',
        '<rect width="100%" height="100%" fill="#f8fafc"/>',
        '<text x="430" y="20" font-family="DejaVu Sans, sans-serif" font-size="11.2" font-weight="bold" fill="#0f172a" text-anchor="middle">'
        'AKSHIMA-BTN-CROSSOVER-AUDIT-20261223: Toy BTN Treewidth/Contraction Wall &amp; Deployed-Curve Cost Floors</text>',
    ]

    # Panel A: log2(ops) vs Curve Bits (10..18b)
    lx0, lx1, ly0, ly1 = 56, 412, 44, 266
    lines.append(
        f'<rect x="{lx0}" y="{ly0}" width="{lx1 - lx0}" height="{ly1 - ly0}" fill="#ffffff" stroke="#cbd5e1" stroke-width="1"/>'
    )
    lines.append(
        f'<text x="{(lx0 + lx1) / 2}" y="36" font-family="DejaVu Sans, sans-serif" font-size="9.0" font-weight="bold" fill="#1e3a8a" text-anchor="middle">'
        'A. Panel 1: Exact Cost (log2 ops) &amp; Treewidth vs Curve Bits</text>'
    )

    def map_lx(b: float) -> float:
        return lx0 + (b - 10.0) / 8.0 * (lx1 - lx0)

    def map_ly(v: float) -> float:
        # y in [0, 115]
        return ly1 - (v / 115.0) * (ly1 - ly0)

    for yv in [0, 20, 40, 60, 80, 100]:
        yp = map_ly(yv)
        lines.append(f'<line x1="{lx0}" y1="{yp:.1f}" x2="{lx1}" y2="{yp:.1f}" stroke="#e2e8f0" stroke-width="0.7"/>')
        lines.append(
            f'<text x="{lx0 - 5}" y="{yp + 3:.1f}" font-family="DejaVu Sans, sans-serif" font-size="7.4" fill="#475569" text-anchor="end">{yv}</text>'
        )
    for r in rungs:
        xp = map_lx(r["bits"])
        lines.append(f'<line x1="{xp:.1f}" y1="{ly0}" x2="{xp:.1f}" y2="{ly1}" stroke="#f1f5f9" stroke-width="0.7"/>')
        lines.append(
            f'<text x="{xp:.1f}" y="{ly1 + 12}" font-family="DejaVu Sans, sans-serif" font-size="7.5" fill="#475569" text-anchor="middle">{r["bits"]}b</text>'
        )
    lines.append(
        f'<text x="{(lx0 + lx1) / 2}" y="{ly1 + 25}" font-family="DejaVu Sans, sans-serif" font-size="7.8" fill="#1e293b" text-anchor="middle">Prime Group Order Bits (30 prime-order curves, 6/rung)</text>'
    )

    series_a = [
        ("BTN log2 FLOPs (total)", [r["median_log2_flops_total"] for r in rungs], "#dc2626", "3,0"),
        ("BTN log2 ops30 (total)", [r["median_log2_ops30_total"] for r in rungs], "#ea580c", "4,2"),
        ("BTN tw_minfill (slope=5.90)", [r["median_tw_minfill"] for r in rungs], "#7c3aed", "2,2"),
        ("Hashed-FB sumset log2 ops", [math.log2(r["median_sumset_ops"]) for r in rungs], "#2563eb", "3,0"),
        ("W=16 Pollard rho log2 ops", [math.log2(r["median_rho_ops"]) for r in rungs], "#15803d", "3,0"),
        ("Planted tw=2 chain log2 FLOPs", [math.log2(r["median_chain_flops"]) for r in rungs], "#0d9488", "4,2"),
    ]
    for idx, (label, vals, col, dash) in enumerate(series_a):
        pts = " ".join(f"{map_lx(r['bits']):.1f},{map_ly(v):.1f}" for r, v in zip(rungs, vals))
        dash_attr = "" if dash == "3,0" else f' stroke-dasharray="{dash}"'
        lines.append(f'<polyline fill="none" stroke="{col}" stroke-width="1.6"{dash_attr} points="{pts}"/>')
        for r, v in zip(rungs, vals):
            lines.append(f'<circle cx="{map_lx(r["bits"]):.1f}" cy="{map_ly(v):.1f}" r="2.1" fill="{col}"/>')
        ly_leg = ly0 + 10 + idx * 10.2
        lines.append(f'<rect x="{lx0 + 6}" y="{ly_leg - 6.5}" width="154" height="9.4" fill="#ffffff" fill-opacity="0.88"/>')
        lines.append(f'<line x1="{lx0 + 9}" y1="{ly_leg - 2}" x2="{lx0 + 22}" y2="{ly_leg - 2}" stroke="{col}" stroke-width="1.6"{dash_attr}/>')
        lines.append(
            f'<text x="{lx0 + 25}" y="{ly_leg + 0.5}" font-family="DejaVu Sans, sans-serif" font-size="6.5" fill="#0f172a">{html.escape(label)}</text>'
        )

    # Panel B: Deployed Curves Bit-Cost Bar Chart (rho vs Call Prefix vs Sparse LA vs Dense LA)
    rx0, rx1, ry0, ry1 = 474, 836, 44, 266
    lines.append(
        f'<rect x="{rx0}" y="{ry0}" width="{rx1 - rx0}" height="{ry1 - ry0}" fill="#ffffff" stroke="#cbd5e1" stroke-width="1"/>'
    )
    lines.append(
        f'<text x="{(rx0 + rx1) / 2}" y="36" font-family="DejaVu Sans, sans-serif" font-size="9.0" font-weight="bold" fill="#1e3a8a" text-anchor="middle">'
        'B. Panel 3: Deployed-Curve Bit-Cost Floors vs Pollard Rho</text>'
    )

    def map_ry(v: float) -> float:
        # range [0, 860] bits
        return ry1 - (v / 860.0) * (ry1 - ry0)

    for yv in [0, 200, 400, 600, 800]:
        yp = map_ry(yv)
        lines.append(f'<line x1="{rx0}" y1="{yp:.1f}" x2="{rx1}" y2="{yp:.1f}" stroke="#e2e8f0" stroke-width="0.7"/>')
        lines.append(
            f'<text x="{rx0 - 5}" y="{yp + 3:.1f}" font-family="DejaVu Sans, sans-serif" font-size="7.4" fill="#475569" text-anchor="end">{yv}b</text>'
        )

    bar_specs = [
        ("rho_bits", "#15803d", "Pollard rho (b_r/2)"),
        ("conservative_call_prefix_bits", "#2563eb", "Cons. Call Prefix"),
        ("bare_sparse_la_bits", "#ea580c", "Sparse LA (w=2)"),
        ("conservative_dense_la_bits", "#dc2626", "Cons. Dense LA (w=3)"),
    ]
    n_groups = len(deployed)
    group_w = (rx1 - rx0 - 16) / n_groups
    bar_w = group_w / 5.2
    for gi, row in enumerate(deployed):
        gx = rx0 + 8 + gi * group_w
        for bi, (key, col, _) in enumerate(bar_specs):
            val = row[key]
            bx = gx + bi * (bar_w + 1.5)
            by = map_ry(val)
            bh = ry1 - by
            lines.append(f'<rect x="{bx:.1f}" y="{by:.1f}" width="{bar_w:.1f}" height="{bh:.1f}" fill="{col}"/>')
        cx = gx + 2 * (bar_w + 1.5)
        lines.append(
            f'<text x="{cx:.1f}" y="{ry1 + 12}" font-family="DejaVu Sans, sans-serif" font-size="7.1" fill="#475569" text-anchor="middle">{html.escape(row["name"])}</text>'
        )
    lines.append(
        f'<text x="{(rx0 + rx1) / 2}" y="{ry1 + 25}" font-family="DejaVu Sans, sans-serif" font-size="7.8" fill="#1e293b" text-anchor="middle">Deployed Curves (all recursion guard u = 0; s &lt;&lt; 2^(2^17))</text>'
    )

    for bi, (_, col, lbl) in enumerate(bar_specs):
        ly_leg = ry0 + 10 + bi * 10.4
        lines.append(f'<rect x="{rx0 + 6}" y="{ly_leg - 6.5}" width="118" height="9.4" fill="#ffffff" fill-opacity="0.88"/>')
        lines.append(f'<rect x="{rx0 + 9}" y="{ly_leg - 5.2}" width="9" height="6.2" fill="{col}"/>')
        lines.append(
            f'<text x="{rx0 + 22}" y="{ly_leg + 0.5}" font-family="DejaVu Sans, sans-serif" font-size="6.6" fill="#0f172a">{html.escape(lbl)}</text>'
        )

    lines.append("</svg>\n")
    SVG_PATH.write_text("\n".join(lines), encoding="utf-8")
    assert SVG_PATH.stat().st_size < 65536, f"REPORT.svg >= 64 KiB: {SVG_PATH.stat().st_size}"


def render_pdf() -> None:
    page_w, page_h = A4
    margin = 10 * mm
    content_w = page_w - 2 * margin

    pdfmetrics.registerFont(TTFont("DejaVu", "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf"))
    pdfmetrics.registerFontFamily(
        "DejaVu", normal="DejaVu", bold="DejaVu", italic="DejaVu", boldItalic="DejaVu"
    )
    styles = getSampleStyleSheet()
    base = ParagraphStyle(
        "Base", parent=styles["BodyText"], fontName="DejaVu", fontSize=6.9, leading=8.9,
        spaceAfter=2.2, textColor=colors.HexColor("#172033"),
    )
    h1 = ParagraphStyle(
        "H1", parent=base, fontName="DejaVu", fontSize=10.6, leading=13.0,
        spaceBefore=1, spaceAfter=3.2, keepWithNext=True, textColor=colors.HexColor("#0f172a"),
    )
    h2 = ParagraphStyle(
        "H2", parent=base, fontName="DejaVu", fontSize=8.7, leading=10.8,
        spaceBefore=4.0, spaceAfter=2.0, keepWithNext=True, textColor=colors.HexColor("#123d68"),
    )
    small = ParagraphStyle("Small", parent=base, fontSize=5.4, leading=6.9, spaceAfter=0.8)
    caption = ParagraphStyle(
        "Caption", parent=small, alignment=TA_CENTER, textColor=colors.HexColor("#475569"),
        spaceBefore=1.0, spaceAfter=2.8,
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
                story.append(Spacer(1, 1.5))
                story.append(drawing)
                story.append(
                    Paragraph(
                        "Figure: Panel 1 exact BTN treewidth/contraction cost vs W=16 Pollard rho and planted tw=2 chain (A), and Panel 3 deployed-curve concrete bit-cost floors (B) [pcc:unverified].",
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
                            ("LEFTPADDING", (0, 0), (-1, -1), 1.8),
                            ("RIGHTPADDING", (0, 0), (-1, -1), 1.8),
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
    sz = PDF_PATH.stat().st_size
    print(f"Wrote {SVG_PATH} ({SVG_PATH.stat().st_size} B) and {PDF_PATH} ({sz} B)")
    assert sz < 65536, f"REPORT.pdf exceeds 64 KiB: {sz}"


def main() -> None:
    meas = json.loads(MEAS_PATH.read_text(encoding="utf-8"))
    generate_svg(meas)
    render_pdf()


if __name__ == "__main__":
    main()
