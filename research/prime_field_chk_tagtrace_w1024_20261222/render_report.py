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
    widths = [8, 32, 128, 512, 1024]
    arms = [
        ("chk_msb_tag_trace", "chk_msb_tag_trace (b=12)", "#2563eb"),
        ("macro_r2_table_walk", "macro_r2 (r^2=256)", "#0d9488"),
        ("macro_r3_table_walk", "macro_r3 (r^3=4096)", "#dc2626"),
    ]
    lookup = {(r["w"], r["arm"]): r for r in MEAS["pooled_w_sweep"]}
    fp256_rows = [r for r in MEAS["panel2_fp_star_256bit_control"] if r["stream"] == "A"]

    svg_w, svg_h = 740, 315
    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{svg_w}" height="{svg_h}" viewBox="0 0 {svg_w} {svg_h}">',
        '<rect width="100%" height="100%" fill="#ffffff"/>',
        f'<text x="{svg_w / 2:.1f}" y="20" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="12.5" font-weight="bold" fill="#0f172a">CHK-TAGTRACE-W1024-SWEEP-20261222: 256-Bit Net ns/Useful-Step Ratio vs F_p* Skip Collapse</text>',
    ]

    # Left panel: 256-bit net ns / useful step ratio across W in {8, 32, 128, 512, 1024}
    pl_x0, pl_x1, p_y0, p_y1 = 52, 465, 42, 265
    pw = pl_x1 - pl_x0
    ph = p_y1 - p_y0
    y_min, y_max = 0.88, 1.12

    def y_l(val: float) -> float:
        return p_y0 + ph * (1.0 - (val - y_min) / (y_max - y_min))

    lines.append(f'<text x="{(pl_x0 + pl_x1) / 2:.1f}" y="35" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="10" font-weight="bold" fill="#1e293b">A. 256-Bit EC Net ns / Useful Step vs plain_batched_affine</text>')
    for gv, lbl, col, dash in [
        (0.90, "0.90x", "#e2e8f0", ""),
        (0.95, "0.95x gate", "#dc2626", ' stroke-dasharray="4,3"'),
        (1.00, "1.00x base", "#0f172a", ' stroke-dasharray="3,2"'),
        (1.05, "1.05x", "#e2e8f0", ""),
        (1.10, "1.10x", "#e2e8f0", ""),
    ]:
        yp = y_l(gv)
        sw = "1.3" if gv in (0.95, 1.00) else "0.8"
        lines.append(f'<line x1="{pl_x0}" y1="{yp:.1f}" x2="{pl_x1}" y2="{yp:.1f}" stroke="{col}" stroke-width="{sw}"{dash}/>')
        lines.append(f'<text x="{pl_x0 - 5}" y="{yp + 3:.1f}" text-anchor="end" font-family="DejaVu Sans, sans-serif" font-size="8.5" fill="#475569">{lbl}</text>')

    gw = pw / len(widths)
    bw = 18
    for gi, w in enumerate(widths):
        cx = pl_x0 + (gi + 0.5) * gw
        lines.append(f'<text x="{cx:.1f}" y="{p_y1 + 15}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="9.5" fill="#0f172a">W={w}</text>')
        for ai, (akey, _albl, color) in enumerate(arms):
            val = lookup[(w, akey)]["net_256_ns_per_useful_ratio"]
            bx = cx + (ai - 1.0) * (bw + 4) - bw / 2.0
            yt = y_l(min(max(val, y_min), y_max))
            yb = y_l(y_min)
            lines.append(f'<rect x="{bx:.1f}" y="{yt:.1f}" width="{bw}" height="{yb - yt:.1f}" fill="{color}" opacity="0.88" rx="1.5"/>')
            lines.append(f'<text x="{bx + bw / 2.0:.1f}" y="{yt - 3:.1f}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="7.2" fill="#1e293b">{val:.2f}</text>')

    # Right panel: F_p^* CHK skip rate vs E(F_p) 0% skip rate across b in {10, 12, 14, 16}
    pr_x0, pr_x1 = 515, 722
    rw = pr_x1 - pr_x0
    lines.append(f'<text x="{(pr_x0 + pr_x1) / 2:.1f}" y="35" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="10" font-weight="bold" fill="#1e293b">B. Unambiguous Skip Rate: F_p* vs E(F_p)</text>')
    for pct in [0, 25, 50, 70, 100]:
        yp = p_y0 + ph * (1.0 - pct / 100.0)
        col = "#16a34a" if pct == 70 else "#e2e8f0"
        dash = ' stroke-dasharray="4,3"' if pct == 70 else ""
        lines.append(f'<line x1="{pr_x0}" y1="{yp:.1f}" x2="{pr_x1}" y2="{yp:.1f}" stroke="{col}" stroke-width="1.0"{dash}/>')
        lines.append(f'<text x="{pr_x0 - 4}" y="{yp + 3:.1f}" text-anchor="end" font-family="DejaVu Sans, sans-serif" font-size="8.5" fill="#475569">{pct}%</text>')

    rgw = rw / len(fp256_rows)
    for idx, row in enumerate(fp256_rows):
        b = row["prefix_b"]
        skip_pct = row["empirical_skip_rate"] * 100.0
        cx = pr_x0 + (idx + 0.5) * rgw
        lines.append(f'<text x="{cx:.1f}" y="{p_y1 + 15}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="9.5" fill="#0f172a">b={b}</text>')
        # F_p^* bar
        yt = p_y0 + ph * (1.0 - skip_pct / 100.0)
        lines.append(f'<rect x="{cx - 16:.1f}" y="{yt:.1f}" width="14" height="{p_y1 - yt:.1f}" fill="#16a34a" opacity="0.88" rx="1.5"/>')
        lines.append(f'<text x="{cx - 9:.1f}" y="{yt - 3:.1f}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="7.2" fill="#14532d">{skip_pct:.0f}%</text>')
        # E(F_p) 0% bar stub
        lines.append(f'<rect x="{cx + 2:.1f}" y="{p_y1 - 2:.1f}" width="14" height="2" fill="#dc2626" rx="1"/>')
        lines.append(f'<text x="{cx + 9:.1f}" y="{p_y1 - 5:.1f}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="7.0" fill="#991b1b">0%</text>')

    # Legend
    lx, ly = 52, 302
    for _ak, albl, color in arms:
        lines.append(f'<rect x="{lx}" y="{ly - 8}" width="10" height="8" fill="{color}" rx="1"/>')
        lines.append(f'<text x="{lx + 14}" y="{ly}" font-family="DejaVu Sans, sans-serif" font-size="8.5" fill="#334155">{html.escape(albl)}</text>')
        lx += 148
    lines.append(f'<rect x="{lx + 10}" y="{ly - 8}" width="10" height="8" fill="#16a34a" rx="1"/>')
    lines.append(f'<text x="{lx + 24}" y="{ly}" font-family="DejaVu Sans, sans-serif" font-size="8.5" fill="#334155">F_p* CHK control</text>')
    lines.append(f'<rect x="{lx + 125}" y="{ly - 8}" width="10" height="8" fill="#dc2626" rx="1"/>')
    lines.append(f'<text x="{lx + 139}" y="{ly}" font-family="DejaVu Sans, sans-serif" font-size="8.5" fill="#334155">E(F_p) oracle (0%)</text>')

    lines.append("</svg>")
    SVG_OUT.write_text("\n".join(lines) + "\n", encoding="utf-8")


def inline_md(text: str) -> str:
    text = html.escape(text)
    text = re.sub(r"\*\*([^*]+)\*\*", r"<b>\1</b>", text)
    text = re.sub(r"`([^`]+)`", r"<font name='DejaVu' size='6.6'>\1</font>", text)
    return text


def render_pdf() -> None:
    pdfmetrics.registerFont(TTFont("DejaVu", "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf"))
    pdfmetrics.registerFontFamily("DejaVu", normal="DejaVu", bold="DejaVu", italic="DejaVu", boldItalic="DejaVu")

    styles = getSampleStyleSheet()
    base = ParagraphStyle("Base", parent=styles["BodyText"], fontName="DejaVu", fontSize=7.2, leading=9.6, spaceAfter=3.0, textColor=colors.HexColor("#172033"))
    h1 = ParagraphStyle("H1", parent=base, fontSize=11.5, leading=14.0, spaceBefore=1, spaceAfter=4, textColor=colors.HexColor("#0f172a"))
    h2 = ParagraphStyle("H2", parent=base, fontSize=9.2, leading=11.4, spaceBefore=5, spaceAfter=2.5, textColor=colors.HexColor("#123d68"))
    tc = ParagraphStyle("TC", parent=base, fontSize=5.6, leading=7.0, spaceAfter=0)

    page_w, page_h = A4
    margin = 10 * mm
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
                story.append(Spacer(1, 4))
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
                    ("GRID", (0, 0), (-1, -1), 0.35, colors.HexColor("#cbd5e1")),
                    ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
                    ("LEFTPADDING", (0, 0), (-1, -1), 2.0),
                    ("RIGHTPADDING", (0, 0), (-1, -1), 2.0),
                    ("TOPPADDING", (0, 0), (-1, -1), 1.6),
                    ("BOTTOMPADDING", (0, 0), (-1, -1), 1.6),
                ]))
                story.append(tbl)
                story.append(Spacer(1, 3.5))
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
    print(f"REPORT.svg: {SVG_OUT.stat().st_size} bytes")
    print(f"REPORT.pdf: {PDF_OUT.stat().st_size} bytes")


if __name__ == "__main__":
    main()
