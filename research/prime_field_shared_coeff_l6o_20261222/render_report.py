#!/usr/bin/env python3
"""Generate REPORT.svg and REPORT.pdf (< 64 KiB) from REPORT.md and results/measurements.json.

Document-generation glue only (adapted from wt-xedni-ff-deg2-20261220/render_report.py):
performs zero curve arithmetic, research measurement, or claim validation.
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
    PageBreak,
    PageTemplate,
    Paragraph,
    Preformatted,
    Spacer,
    Table,
    TableStyle,
)
from svglib.svglib import svg2rlg

ROOT = Path(__file__).resolve().parent
SVG_OUT = ROOT / "REPORT.svg"
PDF_OUT = ROOT / "REPORT.pdf"
MEAS_PATH = ROOT / "results" / "measurements.json"
PAGE_W, PAGE_H = A4
MARGIN = 12 * mm
CONTENT_W = PAGE_W - 2 * MARGIN

pdfmetrics.registerFont(TTFont("DejaVu", "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf"))
pdfmetrics.registerFontFamily(
    "DejaVu", normal="DejaVu", bold="DejaVu", italic="DejaVu", boldItalic="DejaVu"
)

styles = getSampleStyleSheet()
BASE = ParagraphStyle(
    "Base",
    parent=styles["BodyText"],
    fontName="DejaVu",
    fontSize=8.0,
    leading=10.8,
    spaceAfter=3.8,
    textColor=colors.HexColor("#172033"),
)
H1 = ParagraphStyle(
    "H1",
    parent=BASE,
    fontName="DejaVu",
    fontSize=14.6,
    leading=18.2,
    spaceBefore=3,
    spaceAfter=6,
    keepWithNext=True,
    textColor=colors.HexColor("#0f172a"),
)
H2 = ParagraphStyle(
    "H2",
    parent=BASE,
    fontName="DejaVu",
    fontSize=11.2,
    leading=13.8,
    spaceBefore=7,
    spaceAfter=4,
    keepWithNext=True,
    textColor=colors.HexColor("#123d68"),
)
H3 = ParagraphStyle(
    "H3",
    parent=BASE,
    fontName="DejaVu",
    fontSize=9.5,
    leading=12.0,
    spaceBefore=5,
    spaceAfter=3,
    keepWithNext=True,
    textColor=colors.HexColor("#155e75"),
)
SMALL = ParagraphStyle("Small", parent=BASE, fontSize=6.4, leading=8.1, spaceAfter=1.8)
CAPTION = ParagraphStyle(
    "Caption",
    parent=SMALL,
    alignment=TA_CENTER,
    textColor=colors.HexColor("#475569"),
    spaceBefore=4,
    spaceAfter=4,
)
CODE = ParagraphStyle(
    "Code",
    parent=BASE,
    fontName="DejaVu",
    fontSize=6.7,
    leading=8.3,
    backColor=colors.HexColor("#f1f5f9"),
    leftIndent=4,
    rightIndent=4,
    borderPadding=4,
)
QUOTE = ParagraphStyle(
    "Quote",
    parent=BASE,
    leftIndent=10,
    borderColor=colors.HexColor("#94a3b8"),
    borderWidth=0.8,
    borderPadding=4,
    backColor=colors.HexColor("#f8fafc"),
)


def build_svg() -> None:
    data = json.loads(MEAS_PATH.read_text(encoding="utf-8"))
    p3 = [r for r in data["panel3_summaries"] if r["panel"] == "panel3a_l6o"]
    p2 = [
        r
        for r in data["panel2_msolve"]
        if r["system_kind"] == "msolve_f4_graeffe"
        and r["probe_class"] == "planted_sat"
        and r["status"] == "solved"
    ]

    arms = [
        ("per_root_pkm_l6o_dlp", "per_root_pkm L(6O)", "#dc2626"),
        ("quotient_mod_u_l6o_dlp", "quotient_mod_u L(6O)", "#d97706"),
        ("graeffe_tower_l6o_dlp", "graeffe_tower L(6O)", "#7c3aed"),
        ("engineered_mitm_l6o_dlp", "engineered MITM L(6O)", "#0284c7"),
        ("cyclefree_pollard_rho", "cyclefree_pollard_rho", "#16a34a"),
    ]

    w, h = 880, 420
    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">',
        '<rect x="0" y="0" width="880" height="420" fill="#ffffff"/>',
        '<text x="440" y="24" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="13.5" font-weight="bold" fill="#0f172a">'
        "SHARED-COEFF-MEMBERSHIP-L6O-20261222: Cold Blind ECDLP ops30 &amp; Gröbner F4 Macaulay Width [pcc:unverified]</text>",
    ]

    # Left subplot: Cold blind ECDLP log10(median_ops30) vs log2(p)
    lx0, ly0, lw, lh = 62, 52, 355, 295
    lines.append(f'<rect x="{lx0}" y="{ly0}" width="{lw}" height="{lh}" fill="#f8fafc" stroke="#cbd5e1" stroke-width="1"/>')
    lines.append(
        f'<text x="{lx0 + lw/2:.1f}" y="{ly0 - 8}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="10.5" font-weight="bold" fill="#1e3a8a">'
        "Panel 3a: Cold Blind ECDLP Median ops30 (log10) vs log2(p)</text>"
    )
    xmin, xmax = 15.0, 20.0
    ymin, ymax = 3.0, 9.5
    for ytick in range(3, 10):
        yy = ly0 + lh - (ytick - ymin) / (ymax - ymin) * lh
        lines.append(f'<line x1="{lx0}" y1="{yy:.1f}" x2="{lx0+lw}" y2="{yy:.1f}" stroke="#e2e8f0" stroke-width="0.8"/>')
        lines.append(f'<text x="{lx0-6}" y="{yy+3.5:.1f}" text-anchor="end" font-family="DejaVu Sans, sans-serif" font-size="8.5" fill="#475569">10^{ytick}</text>')
    for xtick in [15, 16, 17, 18, 19, 20]:
        xx = lx0 + (xtick - xmin) / (xmax - xmin) * lw
        lines.append(f'<line x1="{xx:.1f}" y1="{ly0}" x2="{xx:.1f}" y2="{ly0+lh}" stroke="#e2e8f0" stroke-width="0.8"/>')
        lines.append(f'<text x="{xx:.1f}" y="{ly0+lh+14}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="8.5" fill="#475569">{xtick}b</text>')

    for arm_id, label, color in arms:
        pts = sorted(
            [(r["log2_p"], math.log10(max(1, r["median_ops30"]))) for r in p3 if r["arm"] == arm_id],
            key=lambda x: x[0],
        )
        if not pts:
            continue
        coords = []
        for xv, yv in pts:
            px = lx0 + (xv - xmin) / (xmax - xmin) * lw
            py = ly0 + lh - (min(ymax, max(ymin, yv)) - ymin) / (ymax - ymin) * lh
            coords.append((px, py))
        poly = " ".join(f"{px:.1f},{py:.1f}" for px, py in coords)
        lines.append(f'<polyline fill="none" stroke="{color}" stroke-width="2.0" points="{poly}"/>')
        for px, py in coords:
            lines.append(f'<circle cx="{px:.1f}" cy="{py:.1f}" r="3.1" fill="{color}"/>')

    # Right subplot: Panel 2 msolve F4 Macaulay matrix width (log10 cols) vs t = log2(|B|)
    rx0, ry0, rw, rh = 492, 52, 355, 295
    lines.append(f'<rect x="{rx0}" y="{ry0}" width="{rw}" height="{rh}" fill="#f8fafc" stroke="#cbd5e1" stroke-width="1"/>')
    lines.append(
        f'<text x="{rx0 + rw/2:.1f}" y="{ry0 - 8}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="10.5" font-weight="bold" fill="#1e3a8a">'
        "Panel 2: msolve F4 Matrix Width (log10 cols) vs Tower Depth t</text>"
    )
    txmin, txmax = 0.8, 4.2
    tymin, tymax = 0.0, 5.2
    for ytick in range(0, 6):
        yy = ry0 + rh - (ytick - tymin) / (tymax - tymin) * rh
        lines.append(f'<line x1="{rx0}" y1="{yy:.1f}" x2="{rx0+rw}" y2="{yy:.1f}" stroke="#e2e8f0" stroke-width="0.8"/>')
        lines.append(f'<text x="{rx0-6}" y="{yy+3.5:.1f}" text-anchor="end" font-family="DejaVu Sans, sans-serif" font-size="8.5" fill="#475569">10^{ytick}</text>')
    for ttick in [1, 2, 3, 4]:
        xx = rx0 + (ttick - txmin) / (txmax - txmin) * rw
        lines.append(f'<line x1="{xx:.1f}" y1="{ry0}" x2="{xx:.1f}" y2="{ry0+rh}" stroke="#e2e8f0" stroke-width="0.8"/>')
        lines.append(f'<text x="{xx:.1f}" y="{ry0+rh+14}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="8.5" fill="#475569">t={ttick} (|B|={1<<ttick})</text>')

    k_styles = [
        (2, "k=2 L(3O) neg-ctrl", "#64748b"),
        (3, "k=3 L(4O) (gate e<0.5)", "#0284c7"),
        (4, "k=4 L(5O) (gate e<1.0)", "#d97706"),
        (5, "k=5 L(6O) (gate e<1.5)", "#dc2626"),
    ]
    for k_val, k_lbl, k_col in k_styles:
        pts_k = []
        for tv in [1, 2, 3, 4]:
            rows_kt = [r["matrix_width"] for r in p2 if r["k"] == k_val and r["t"] == tv and r["matrix_width"] > 0]
            if rows_kt:
                avg_w = sum(rows_kt) / len(rows_kt)
                pts_k.append((tv, math.log10(max(1.0, avg_w))))
        if not pts_k:
            continue
        coords = []
        for tv, yv in pts_k:
            px = rx0 + (tv - txmin) / (txmax - txmin) * rw
            py = ry0 + rh - (min(tymax, max(tymin, yv)) - tymin) / (tymax - tymin) * rh
            coords.append((px, py))
        poly = " ".join(f"{px:.1f},{py:.1f}" for px, py in coords)
        lines.append(f'<polyline fill="none" stroke="{k_col}" stroke-width="2.1" points="{poly}"/>')
        for px, py in coords:
            lines.append(f'<rect x="{px-3:.1f}" y="{py-3:.1f}" width="6" height="6" fill="{k_col}"/>')

    # Bottom legends
    leg_y = 382
    for idx, (_, label, color) in enumerate(arms):
        lx = 36 + idx * 168
        lines.append(f'<line x1="{lx}" y1="{leg_y}" x2="{lx+16}" y2="{leg_y}" stroke="{color}" stroke-width="2.4"/>')
        lines.append(f'<text x="{lx+20}" y="{leg_y+3.5}" font-family="DejaVu Sans, sans-serif" font-size="8.2" fill="#1e293b">{html.escape(label)}</text>')
    leg_y2 = 403
    for idx, (_, k_lbl, k_col) in enumerate(k_styles):
        lx = 80 + idx * 195
        lines.append(f'<rect x="{lx}" y="{leg_y2-4}" width="8" height="8" fill="{k_col}"/>')
        lines.append(f'<text x="{lx+13}" y="{leg_y2+3.5}" font-family="DejaVu Sans, sans-serif" font-size="8.2" fill="#1e293b">{html.escape(k_lbl)}</text>')

    lines.append("</svg>\n")
    SVG_OUT.write_text("\n".join(lines), encoding="utf-8")


def inline(text: str) -> str:
    text = text.strip()
    replacements = {
        r"\approx": "≈",
        r"\equiv": "≡",
        r"\iff": "⇔",
        r"\implies": "⇒",
        r"\to": "→",
        r"\mapsto": "↦",
        r"\geq": "≥",
        r"\leq": "≤",
        r"\ge": "≥",
        r"\le": "≤",
        r"\ne": "≠",
        r"\neq": "≠",
        r"\in": "∈",
        r"\notin": "∉",
        r"\subset": "⊂",
        r"\times": "×",
        r"\cdot": "·",
        r"\pm": "±",
        r"\Theta": "Θ",
        r"\Omega": "Ω",
        r"\Delta": "Δ",
        r"\rho": "ρ",
        r"\xi": "ξ",
        r"\sum": "∑",
        r"\prod": "∏",
        r"\sqrt": "√",
        r"\mathcal{L}": "L",
        r"\mathcal{O}": "O",
        r"\mathcal{C}": "C",
        r"\mathbb{F}": "F",
        r"\mathbb{Z}": "Z",
        r"\mathbb{A}": "A",
        r"$$": "",
        r"$": "",
        r"\{": "{",
        r"\}": "}",
    }
    for src, tgt in replacements.items():
        text = text.replace(src, tgt)
    parts = re.split(r"(`[^`]+`)", text)
    out_parts = []
    for part in parts:
        if part.startswith("`") and part.endswith("`") and len(part) >= 2:
            code_txt = html.escape(part[1:-1], quote=False)
            out_parts.append(f'<font name="DejaVu" color="#7c2d12">{code_txt}</font>')
        else:
            esc = html.escape(part, quote=False)
            esc = re.sub(r"\*\*([^*]+)\*\*", r"<b>\1</b>", esc)
            esc = re.sub(r"(?<!\*)\*([^*]+)\*(?!\*)", r"<i>\1</i>", esc)
            esc = re.sub(
                r"\[([^\]]+)\]\(([^)]+)\)",
                r'<link href="\2" color="#1d4ed8">\1</link>',
                esc,
            )
            out_parts.append(esc)
    return "".join(out_parts)


def table_flow(rows: list[list[str]]) -> Table:
    ncols = len(rows[0])
    widths = [CONTENT_W / ncols] * ncols
    data = []
    for ridx, row in enumerate(rows):
        style = ParagraphStyle(
            f"Cell{ridx}",
            parent=SMALL,
            fontName="DejaVu",
            textColor=colors.white if ridx == 0 else colors.HexColor("#172033"),
        )
        data.append([Paragraph(inline(cell), style) for cell in row])
    tbl = Table(data, colWidths=widths, repeatRows=1, hAlign="LEFT", splitByRow=1)
    tbl.setStyle(
        TableStyle(
            [
                ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#1e496f")),
                ("GRID", (0, 0), (-1, -1), 0.35, colors.HexColor("#94a3b8")),
                ("VALIGN", (0, 0), (-1, -1), "TOP"),
                ("LEFTPADDING", (0, 0), (-1, -1), 2.2),
                ("RIGHTPADDING", (0, 0), (-1, -1), 2.2),
                ("TOPPADDING", (0, 0), (-1, -1), 2.0),
                ("BOTTOMPADDING", (0, 0), (-1, -1), 2.0),
                ("ROWBACKGROUNDS", (0, 1), (-1, -1), [colors.white, colors.HexColor("#f1f5f9")]),
            ]
        )
    )
    return tbl


def markdown_flow(path: Path) -> list:
    lines = path.read_text(encoding="utf-8").splitlines()
    flow: list = []
    i = 0
    while i < len(lines):
        line = lines[i]
        if not line.strip() or line.strip().startswith("!["):
            i += 1
            continue
        if line.startswith("```"):
            i += 1
            code = []
            while i < len(lines) and not lines[i].startswith("```"):
                code.append(lines[i])
                i += 1
            i += 1
            flow.append(Preformatted("\n".join(code), CODE))
            flow.append(Spacer(1, 3))
            continue
        if line.startswith("|"):
            raw = []
            while i < len(lines) and lines[i].startswith("|"):
                raw.append(lines[i])
                i += 1
            rows = []
            for ridx, item in enumerate(raw):
                cells = [c.strip() for c in item.strip().strip("|").split("|")]
                if ridx == 1 and all(re.fullmatch(r":?-{3,}:?", c or "---") for c in cells):
                    continue
                rows.append(cells)
            if rows and all(len(r) == len(rows[0]) for r in rows):
                flow.append(table_flow(rows))
                flow.append(Spacer(1, 4))
            else:
                flow.append(Preformatted("\n".join(raw), CODE))
            continue
        heading = re.match(r"^(#{1,3})\s+(.*)", line)
        if heading:
            lvl = len(heading.group(1))
            flow.append(Paragraph(inline(heading.group(2)), {1: H1, 2: H2, 3: H3}[lvl]))
            i += 1
            continue
        if line.startswith(">"):
            quote = []
            while i < len(lines) and lines[i].startswith(">"):
                quote.append(lines[i].lstrip("> "))
                i += 1
            flow.append(Paragraph(inline(" ".join(quote)), QUOTE))
            continue
        item = re.match(r"^\s*(?:[-*]|\d+\.)\s+(.*)", line)
        if item:
            bullet = "•" if not re.match(r"^\s*\d+\.", line) else line.strip().split()[0]
            flow.append(Paragraph(inline(item.group(1)), BASE, bulletText=bullet))
            i += 1
            continue
        para = [line.strip()]
        i += 1
        while i < len(lines):
            nxt = lines[i]
            if (
                not nxt.strip()
                or nxt.startswith(("#", "|", "```", ">", "!["))
                or re.match(r"^\s*(?:[-*]|\d+\.)\s+", nxt)
            ):
                break
            para.append(nxt.strip())
            i += 1
        flow.append(Paragraph(inline(" ".join(para)), BASE))
    return flow


def footer(canvas, doc):
    canvas.saveState()
    canvas.setFont("DejaVu", 6.6)
    canvas.setFillColor(colors.HexColor("#64748b"))
    canvas.drawString(
        MARGIN,
        7 * mm,
        "SHARED-COEFF-MEMBERSHIP-L6O-20261222 · LEAD-ICP-shared-coefficient-membership · 2026-12-22 [pcc:unverified]",
    )
    canvas.drawRightString(PAGE_W - MARGIN, 7 * mm, f"page {doc.page}")
    canvas.restoreState()


def _unify_drawing_fonts(node) -> None:
    if hasattr(node, "fontName"):
        node.fontName = "DejaVu"
    for child in getattr(node, "contents", []) or []:
        _unify_drawing_fonts(child)


def build_pdf() -> None:
    doc = BaseDocTemplate(
        str(PDF_OUT),
        pagesize=A4,
        pageCompression=1,
        leftMargin=MARGIN,
        rightMargin=MARGIN,
        topMargin=11 * mm,
        bottomMargin=12 * mm,
        title="SHARED-COEFF-MEMBERSHIP-L6O-20261222: Shared divisor-coefficient membership in L((k+1)O)",
        author="Isogeny Labs cryptanalysis research",
        subject="Closing LEAD-ICP-shared-coefficient-membership via L(6O) shared Graeffe, quotient-ring, and msolve F4 benchmarks",
    )
    frame = Frame(doc.leftMargin, doc.bottomMargin, doc.width, doc.height, id="main")
    doc.addPageTemplates([PageTemplate(id="report", frames=[frame], onPage=footer)])
    story = markdown_flow(ROOT / "REPORT.md")
    story.append(PageBreak())
    story.append(Paragraph("Visual Scaling Summary: Cold Blind ECDLP & Gröbner F4 Matrix Growth", H1))
    drawing = svg2rlg(str(SVG_OUT))
    _unify_drawing_fonts(drawing)
    scale = min(doc.width / drawing.width, 220 * mm / drawing.height)
    drawing.width *= scale
    drawing.height *= scale
    drawing.scale(scale, scale)
    story.append(drawing)
    story.append(
        Paragraph(
            "Left: Cold blind ECDLP median ops30 across 6 Proth primes (Stream A + A'). Right: msolve Gröbner F4 Macaulay matrix width across arities k in {2,3,4,5} and tower depths t [pcc:unverified].",
            CAPTION,
        )
    )
    doc.build(story)


if __name__ == "__main__":
    build_svg()
    build_pdf()
    print(f"SVG: {SVG_OUT.stat().st_size} bytes, PDF: {PDF_OUT.stat().st_size} bytes")
