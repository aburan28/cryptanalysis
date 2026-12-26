#!/usr/bin/env python3
"""Render REPORT.md and REPORT.svg into REPORT.pdf (< 64 KiB).

Document-generation glue only: performs zero curve arithmetic, research
measurement, or claim validation. Requires reportlab and svglib.
"""
from __future__ import annotations

import html
import json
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
    Preformatted,
    Spacer,
    Table,
    TableStyle,
)
from svglib.svglib import svg2rlg

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "results" / "measurements.json"
SVG_OUT = ROOT / "REPORT.svg"
PDF_OUT = ROOT / "REPORT.pdf"
MD_IN = ROOT / "REPORT.md"

PAGE_W, PAGE_H = A4
MARGIN = 13 * mm
CONTENT_W = PAGE_W - 2 * MARGIN

pdfmetrics.registerFont(TTFont("DejaVu", "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf"))
pdfmetrics.registerFontFamily(
    "DejaVu", normal="DejaVu", bold="DejaVu", italic="DejaVu", boldItalic="DejaVu"
)

styles = getSampleStyleSheet()
BASE = ParagraphStyle(
    "Base", parent=styles["BodyText"], fontName="DejaVu", fontSize=8.0, leading=11.0,
    spaceAfter=4.0, textColor=colors.HexColor("#172033"),
)
H1 = ParagraphStyle(
    "H1", parent=BASE, fontName="DejaVu", fontSize=14.8, leading=18.5,
    spaceBefore=3, spaceAfter=6, keepWithNext=True, textColor=colors.HexColor("#0f172a"),
)
H2 = ParagraphStyle(
    "H2", parent=BASE, fontName="DejaVu", fontSize=11.0, leading=14.0,
    spaceBefore=7, spaceAfter=4, keepWithNext=True, textColor=colors.HexColor("#123d68"),
)
H3 = ParagraphStyle(
    "H3", parent=BASE, fontName="DejaVu", fontSize=9.4, leading=12.0,
    spaceBefore=5, spaceAfter=3, keepWithNext=True, textColor=colors.HexColor("#155e75"),
)
SMALL = ParagraphStyle("Small", parent=BASE, fontSize=6.6, leading=8.4, spaceAfter=2)
CAPTION = ParagraphStyle(
    "Caption", parent=SMALL, alignment=TA_CENTER, textColor=colors.HexColor("#475569"),
    spaceBefore=4, spaceAfter=5,
)
CODE = ParagraphStyle(
    "Code", parent=BASE, fontName="DejaVu", fontSize=6.8, leading=8.5,
    backColor=colors.HexColor("#f1f5f9"), leftIndent=4, rightIndent=4, borderPadding=4,
)


def build_svg(m: dict) -> None:
    by_bits = m["by_bits"]
    w, h = 760, 300
    left, right, top, bottom = 58, 22, 42, 48
    pw = (w - left - right - 40) / 2
    ph = h - top - bottom

    def draw_panel(px: float, title: str, key: str, ci_key: str, y_min: float, y_max: float) -> str:
        out = []
        out.append(f'<text x="{px + pw/2:.1f}" y="{top - 14}" text-anchor="middle" font-family="DejaVu Sans,sans-serif" font-size="11.5" font-weight="bold" fill="#0f172a">{html.escape(title)}</text>')
        out.append(f'<rect x="{px:.1f}" y="{top}" width="{pw:.1f}" height="{ph:.1f}" fill="#f8fafc" stroke="#cbd5e1" stroke-width="1"/>')
        def sy(v: float) -> float:
            vc = max(y_min, min(y_max, v))
            return top + ph - (vc - y_min) / (y_max - y_min) * ph
        # Grid & y ticks
        steps = 5
        for i in range(steps + 1):
            val = y_min + (y_max - y_min) * i / steps
            yy = sy(val)
            out.append(f'<line x1="{px:.1f}" y1="{yy:.1f}" x2="{px+pw:.1f}" y2="{yy:.1f}" stroke="#e2e8f0" stroke-width="0.8"/>')
            out.append(f'<text x="{px - 6:.1f}" y="{yy + 3:.1f}" text-anchor="end" font-family="DejaVu Sans,sans-serif" font-size="8.5" fill="#475569">{val:.2f}x</text>')
        # 1.00x baseline line
        y1 = sy(1.0)
        out.append(f'<line x1="{px:.1f}" y1="{y1:.1f}" x2="{px+pw:.1f}" y2="{y1:.1f}" stroke="#0f172a" stroke-dasharray="4,3" stroke-width="1.1"/>')
        # Falsifier line
        if key == "steps_ratio":
            yf = sy(0.90)
            out.append(f'<line x1="{px:.1f}" y1="{yf:.1f}" x2="{px+pw:.1f}" y2="{yf:.1f}" stroke="#dc2626" stroke-dasharray="2,2" stroke-width="1.0"/>')
            out.append(f'<text x="{px+pw-4:.1f}" y="{yf+10:.1f}" text-anchor="end" font-family="DejaVu Sans,sans-serif" font-size="7.5" fill="#dc2626">falsifier 0.90x</text>')
        else:
            yf = sy(0.95)
            out.append(f'<line x1="{px:.1f}" y1="{yf:.1f}" x2="{px+pw:.1f}" y2="{yf:.1f}" stroke="#dc2626" stroke-dasharray="2,2" stroke-width="1.0"/>')
            out.append(f'<text x="{px+pw-4:.1f}" y="{yf+10:.1f}" text-anchor="end" font-family="DejaVu Sans,sans-serif" font-size="7.5" fill="#dc2626">falsifier 0.95x</text>')

        series = [
            ("rho_velu_transport_only", "#0284c7", -8),
            ("rho_iso_dual_walk", "#d97706", 8),
        ]
        for arm, col, dx in series:
            pts = []
            for idx, row in enumerate(by_bits):
                cx = px + (idx + 0.5) * pw / len(by_bits) + dx
                val = row[arm][key]
                lo, hi = row[arm][ci_key]
                cy, clo, chi = sy(val), sy(lo), sy(hi)
                pts.append((cx, cy))
                out.append(f'<line x1="{cx:.1f}" y1="{clo:.1f}" x2="{cx:.1f}" y2="{chi:.1f}" stroke="{col}" stroke-width="1.4"/>')
                out.append(f'<line x1="{cx-3.5:.1f}" y1="{clo:.1f}" x2="{cx+3.5:.1f}" y2="{clo:.1f}" stroke="{col}" stroke-width="1.2"/>')
                out.append(f'<line x1="{cx-3.5:.1f}" y1="{chi:.1f}" x2="{cx+3.5:.1f}" y2="{chi:.1f}" stroke="{col}" stroke-width="1.2"/>')
                out.append(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="3.4" fill="{col}" stroke="#ffffff" stroke-width="0.8"/>')
            poly = " ".join(f"{x:.1f},{y:.1f}" for x, y in pts)
            out.append(f'<polyline fill="none" stroke="{col}" stroke-width="1.4" points="{poly}"/>')

        for idx, row in enumerate(by_bits):
            cx = px + (idx + 0.5) * pw / len(by_bits)
            out.append(f'<text x="{cx:.1f}" y="{top+ph+15:.1f}" text-anchor="middle" font-family="DejaVu Sans,sans-serif" font-size="9" fill="#334155">{row["bits"]}b</text>')
        return "\n".join(out)

    max_wall = max(r["rho_iso_dual_walk"]["wall_ns_ci95"][1] for r in by_bits)
    wall_hi = max(1.6, round(max_wall + 0.15, 1))
    svg = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">',
        f'<rect width="{w}" height="{h}" fill="#ffffff"/>',
        '<text x="380" y="19" text-anchor="middle" font-family="DejaVu Sans,sans-serif" font-size="13" font-weight="bold" fill="#0f172a">ISOGENY-WALK-RHO-20261222: Ratios vs rho_neg_single (95% CI, [pcc:unverified])</text>',
        draw_panel(left, "Walk Steps Ratio vs Baseline", "steps_ratio", "steps_ci95", 0.70, 1.35),
        draw_panel(left + pw + 40, "Wall-Clock ns/solve Ratio vs Baseline", "wall_ns_ratio", "wall_ns_ci95", 0.70, wall_hi),
        f'<g transform="translate(185,{h-18})">',
        '<circle cx="0" cy="-3" r="4" fill="#0284c7"/>',
        '<text x="8" y="0" font-family="DejaVu Sans,sans-serif" font-size="9" fill="#1e293b">rho_velu_transport_only</text>',
        '<circle cx="170" cy="-3" r="4" fill="#d97706"/>',
        '<text x="178" y="0" font-family="DejaVu Sans,sans-serif" font-size="9" fill="#1e293b">rho_iso_dual_walk (full Velu cost charged)</text>',
        '</g>',
        '</svg>',
    ]
    SVG_OUT.write_text("\n".join(svg) + "\n")


def inline(text: str) -> str:
    text = html.escape(text.strip())
    text = re.sub(r"`([^`]+)`", r'<font face="DejaVu" size="7.2" color="#0f172a">\1</font>', text)
    text = re.sub(r"\*\*([^*]+)\*\*", r"<b>\1</b>", text)
    return text


def build_pdf() -> None:
    md_lines = MD_IN.read_text().splitlines()
    story = []
    i = 0
    while i < len(md_lines):
        line = md_lines[i].rstrip()
        if not line:
            i += 1
            continue
        if line.startswith("# "):
            story.append(Paragraph(inline(line[2:]), H1))
            i += 1
        elif line.startswith("## "):
            story.append(Paragraph(inline(line[3:]), H2))
            i += 1
        elif line.startswith("### "):
            story.append(Paragraph(inline(line[4:]), H3))
            i += 1
        elif line.startswith("```"):
            buf = []
            i += 1
            while i < len(md_lines) and not md_lines[i].startswith("```"):
                buf.append(md_lines[i])
                i += 1
            i += 1
            story.append(Preformatted("\n".join(buf), CODE))
            story.append(Spacer(1, 3))
        elif line.startswith("|"):
            rows = []
            while i < len(md_lines) and md_lines[i].strip().startswith("|"):
                parts = [c.strip() for c in md_lines[i].strip().strip("|").split("|")]
                if not all(set(p) <= set("-: ") for p in parts):
                    rows.append([Paragraph(inline(c), SMALL) for c in parts])
                i += 1
            if rows:
                ncols = max(len(r) for r in rows)
                col_w = CONTENT_W / ncols
                t = Table(rows, colWidths=[col_w] * ncols, repeatRows=1)
                t.setStyle(TableStyle([
                    ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#e2e8f0")),
                    ("GRID", (0, 0), (-1, -1), 0.4, colors.HexColor("#cbd5e1")),
                    ("VALIGN", (0, 0), (-1, -1), "TOP"),
                    ("LEFTPADDING", (0, 0), (-1, -1), 3),
                    ("RIGHTPADDING", (0, 0), (-1, -1), 3),
                    ("TOPPADDING", (0, 0), (-1, -1), 2),
                    ("BOTTOMPADDING", (0, 0), (-1, -1), 2),
                ]))
                story.append(t)
                story.append(Spacer(1, 4))
        elif line.startswith("- "):
            story.append(Paragraph("• " + inline(line[2:]), BASE))
            i += 1
        else:
            story.append(Paragraph(inline(line), BASE))
            i += 1

    if SVG_OUT.is_file():
        drawing = svg2rlg(str(SVG_OUT))
        if drawing is not None:
            scale = min(CONTENT_W / drawing.width, 82 * mm / drawing.height)
            drawing.width *= scale
            drawing.height *= scale
            drawing.scale(scale, scale)
            story.append(Spacer(1, 6))
            story.append(drawing)
            story.append(Paragraph("Figure 1: Steps and wall-clock ratios vs rho_neg_single (95% CI, [pcc:unverified]).", CAPTION))

    doc = BaseDocTemplate(str(PDF_OUT), pagesize=A4, leftMargin=MARGIN, rightMargin=MARGIN, topMargin=MARGIN, bottomMargin=MARGIN)
    frame = Frame(MARGIN, MARGIN, CONTENT_W, PAGE_H - 2 * MARGIN, id="main")
    doc.addPageTemplates([PageTemplate(id="main", frames=[frame])])
    doc.build(story)


def main() -> None:
    m = json.loads(DATA.read_text())
    build_svg(m)
    if MD_IN.is_file():
        build_pdf()
    print(f"SVG={SVG_OUT.stat().st_size} bytes, PDF={PDF_OUT.stat().st_size if PDF_OUT.is_file() else 0} bytes")


if __name__ == "__main__":
    main()
