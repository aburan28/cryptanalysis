#!/usr/bin/env python3
"""Render REPORT.svg and REPORT.pdf (< 64 KiB each) from results/measurements.json and REPORT.md.

Document-generation glue only: performs zero curve arithmetic, research measurement, or validation.
Adapted from research/prime_field_xedni_ff_deg2_20261220/render_report.py.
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
MARGIN = 13 * mm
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
    fontSize=11.0,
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
    fontSize=9.4,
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
    borderPadding=5,
    backColor=colors.HexColor("#f8fafc"),
)


def build_svg() -> None:
    data = json.loads(MEAS_PATH.read_text(encoding="utf-8"))
    census = data["panel1_summation_census"]
    p3a = data["panel3a_form_lattice_sa19"]
    p4 = [c for c in data["panel4_cold_blind_dlp"] if c["stream"] == "A"]

    lines: list[str] = []
    w, h = 940, 620
    lines.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">'
    )
    lines.append('<rect x="0" y="0" width="940" height="620" fill="#f8fafc"/>')
    lines.append(
        '<rect x="14" y="12" width="912" height="48" rx="6" fill="#0f172a"/>'
    )
    lines.append(
        '<text x="28" y="34" fill="#ffffff" font-family="DejaVu Sans" font-size="14" font-weight="bold">'
        "NON-WEIERSTRASS-SUMMATION-MODELS-20261222 — S_3 Census, SA-19 Reach &amp; Cold Blind ECDLP [pcc:unverified]"
        "</text>"
    )
    lines.append(
        '<text x="28" y="51" fill="#cbd5e1" font-family="DejaVu Sans" font-size="10">'
        "Verdict: REFUTED (320/320 blind solves [x]G==Q across E_Ed / E_Mont / E_W; Lean 4: 29 theorems, 0 sorry)"
        "</text>"
    )

    # Panel A (top-left): SA-19 Certificate Budget w & Theoretical Reach 1/w across 7 projections
    lines.append(
        '<rect x="14" y="72" width="446" height="254" rx="6" fill="#ffffff" stroke="#cbd5e1"/>'
    )
    lines.append(
        '<text x="26" y="92" fill="#0f172a" font-family="DejaVu Sans" font-size="11.5" font-weight="bold">'
        "A. 3-Point Coordinate Summation S_3 Certificate Budget w [pcc:unverified]"
        "</text>"
    )
    labels = {
        "twisted_edwards_y": "Edwards y (2,2,2)",
        "montgomery_x": "Montgomery x (2,2,2)",
        "weierstrass_x": "Weierstrass x (2,2,2)",
        "weierstrass_x_b0": "Weierstrass b=0 (2,2,2)",
        "jacobi_quartic_u": "Jacobi Quartic u (4,4,4)",
        "jacobi_quartic_v": "Jacobi Quartic v (8,8,8)",
        "hesse_cubic_u": "Hesse Cubic u (9,9,9)",
    }
    order = [
        "twisted_edwards_y",
        "montgomery_x",
        "weierstrass_x",
        "weierstrass_x_b0",
        "jacobi_quartic_u",
        "jacobi_quartic_v",
        "hesse_cubic_u",
    ]
    cmap = {r["model_id"]: r for r in census}
    for idx, mid in enumerate(order):
        r = cmap[mid]
        y = 114 + idx * 29
        bw = min(210.0, 26.0 * math.log2(r["sa19_budget_w"] + 1))
        col = "#0284c7" if mid == "twisted_edwards_y" else ("#334155" if r["sa19_budget_w"] == 9 else "#dc2626")
        lines.append(
            f'<text x="26" y="{y + 12}" fill="#1e293b" font-family="DejaVu Sans" font-size="9.2">{labels[mid]}</text>'
        )
        lines.append(
            f'<rect x="172" y="{y}" width="{bw:.1f}" height="16" rx="3" fill="{col}"/>'
        )
        lines.append(
            f'<text x="{178 + bw:.1f}" y="{y + 12}" fill="#0f172a" font-family="DejaVu Sans" font-size="8.8">'
            f'w={r["sa19_budget_w"]} ({r["monomial_count"]} monoms, 1/w={r["form_lattice_reach_theory"]:.3f})</text>'
        )

    # Panel B (top-right): Bivariate SA-19 Form-Lattice Small-Root Recovery vs beta on p62
    lines.append(
        '<rect x="474" y="72" width="452" height="254" rx="6" fill="#ffffff" stroke="#cbd5e1"/>'
    )
    lines.append(
        '<text x="486" y="92" fill="#0f172a" font-family="DejaVu Sans" font-size="11.5" font-weight="bold">'
        "B. Bivariate SA-19 Form-Lattice Recovery vs beta (p62) [pcc:unverified]"
        "</text>"
    )
    gx0, gy0, gw, gh = 524, 112, 376, 172
    lines.append(
        f'<rect x="{gx0}" y="{gy0}" width="{gw}" height="{gh}" fill="#f8fafc" stroke="#94a3b8"/>'
    )
    # 50% threshold dashed line
    y50 = gy0 + gh * 0.5
    lines.append(
        f'<line x1="{gx0}" y1="{y50:.1f}" x2="{gx0 + gw}" y2="{y50:.1f}" stroke="#64748b" stroke-dasharray="4,3"/>'
    )
    lines.append(
        f'<text x="{gx0 - 30}" y="{y50 + 3:.1f}" fill="#475569" font-family="DejaVu Sans" font-size="8.5">50%</text>'
    )
    betas = sorted({c["beta"] for c in p3a["cells"]})
    bmin, bmax = min(betas), max(betas)
    for b in [0.095, 0.110, 0.125, 0.140]:
        xp = gx0 + (b - bmin) / (bmax - bmin) * gw
        lines.append(
            f'<line x1="{xp:.1f}" y1="{gy0}" x2="{xp:.1f}" y2="{gy0 + gh}" stroke="#e2e8f0"/>'
        )
        lines.append(
            f'<text x="{xp - 14:.1f}" y="{gy0 + gh + 14}" fill="#334155" font-family="DejaVu Sans" font-size="8.5">{b:.3f}</text>'
        )

    series_cfg = [
        ("twisted_edwards_y", "#0284c7", f'Edwards y beta*={p3a["edwards_beta_star_50pct"]:.4f}'),
        ("montgomery_x", "#16a34a", f'Montgomery x beta*={p3a["montgomery_beta_star_50pct"]:.4f}'),
        ("weierstrass_x", "#dc2626", f'Weierstrass x beta*={p3a["weierstrass_beta_star_50pct"]:.4f}'),
    ]
    for s_idx, (mname, col, leg) in enumerate(series_cfg):
        pts = []
        for c in sorted(
            [x for x in p3a["cells"] if x["model"] == mname], key=lambda x: x["beta"]
        ):
            xp = gx0 + (c["beta"] - bmin) / (bmax - bmin) * gw
            rate = c["vector_proportional"] / max(1, c["trials"])
            yp = gy0 + gh * (1.0 - rate)
            pts.append(f"{xp:.1f},{yp:.1f}")
            lines.append(f'<circle cx="{xp:.1f}" cy="{yp:.1f}" r="3.2" fill="{col}"/>')
        lines.append(
            f'<polyline fill="none" stroke="{col}" stroke-width="2.0" points="{" ".join(pts)}"/>'
        )
        lx = 500 + s_idx * 140
        lines.append(f'<rect x="{lx}" y="306" width="10" height="10" fill="{col}"/>')
        lines.append(
            f'<text x="{lx + 14}" y="315" fill="#1e293b" font-family="DejaVu Sans" font-size="8.4">{leg}</text>'
        )

    # Panel C (bottom): End-to-End Cold Blind ECDLP log10(median ops30) across 16, 18, 20, 22 bits (Stream A)
    lines.append(
        '<rect x="14" y="338" width="912" height="268" rx="6" fill="#ffffff" stroke="#cbd5e1"/>'
    )
    lines.append(
        '<text x="26" y="358" fill="#0f172a" font-family="DejaVu Sans" font-size="11.5" font-weight="bold">'
        "C. Cold Blind ECDLP Median ops30 (log10 scale, Stream A, 16..22 bits, 100% [x]G==Q) [pcc:unverified]"
        "</text>"
    )
    cx0, cy0, cw, ch = 72, 376, 824, 186
    lines.append(
        f'<rect x="{cx0}" y="{cy0}" width="{cw}" height="{ch}" fill="#f8fafc" stroke="#94a3b8"/>'
    )
    lmin, lmax = 3.5, 8.5
    for lv in [4, 5, 6, 7, 8]:
        yp = cy0 + ch * (1.0 - (lv - lmin) / (lmax - lmin))
        lines.append(
            f'<line x1="{cx0}" y1="{yp:.1f}" x2="{cx0 + cw}" y2="{yp:.1f}" stroke="#e2e8f0"/>'
        )
        lines.append(
            f'<text x="{cx0 - 38}" y="{yp + 3:.1f}" fill="#475569" font-family="DejaVu Sans" font-size="8.5">10^{lv}</text>'
        )
    bits_list = [16, 18, 20, 22]
    for b in bits_list:
        xp = cx0 + (b - 16) / 6.0 * (cw - 80) + 40
        lines.append(
            f'<text x="{xp - 16:.1f}" y="{cy0 + ch + 15}" fill="#1e293b" font-family="DejaVu Sans" font-size="9.0">{b} bits</text>'
        )
    arms_cfg = [
        ("edwards_coppersmith_s3", "#9333ea", "edwards_coppersmith_s3"),
        ("edwards_m5_ic", "#0284c7", "edwards_m5_ic"),
        ("montgomery_m5_ic", "#16a34a", "montgomery_m5_ic"),
        ("weierstrass_m5_ic", "#ea580c", "weierstrass_m5_ic"),
        ("cyclefree_pollard_rho", "#0f172a", "cyclefree_pollard_rho"),
    ]
    for a_idx, (aname, col, aleg) in enumerate(arms_cfg):
        pts = []
        for b in bits_list:
            row = next(c for c in p4 if c["bits"] == b and c["arm"] == aname)
            xp = cx0 + (b - 16) / 6.0 * (cw - 80) + 40
            lv = math.log10(max(1, row["median_cold_ops30"]))
            yp = cy0 + ch * (1.0 - (lv - lmin) / (lmax - lmin))
            pts.append(f"{xp:.1f},{yp:.1f}")
            lines.append(f'<circle cx="{xp:.1f}" cy="{yp:.1f}" r="3.5" fill="{col}"/>')
        lines.append(
            f'<polyline fill="none" stroke="{col}" stroke-width="2.2" points="{" ".join(pts)}"/>'
        )
        lx = 60 + a_idx * 172
        lines.append(f'<rect x="{lx}" y="584" width="11" height="11" fill="{col}"/>')
        lines.append(
            f'<text x="{lx + 15}" y="593" fill="#1e293b" font-family="DejaVu Sans" font-size="8.6">{aleg}</text>'
        )

    lines.append("</svg>\n")
    SVG_OUT.write_text("\n".join(lines), encoding="utf-8")


def inline(text: str) -> str:
    text = text.strip()
    replacements = {
        r"\approx": "≈",
        r"\equiv": "≡",
        r"\iff": "⇔",
        r"\implies": "⇒",
        r"\leftrightarrow": "↔",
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
        r"\cup": "∪",
        r"\times": "×",
        r"\cdot": "·",
        r"\pm": "±",
        r"\mp": "∓",
        r"\Omega": "Ω",
        r"\Theta": "Θ",
        r"\Delta": "Δ",
        r"\beta": "β",
        r"\alpha": "α",
        r"\gamma": "γ",
        r"\delta": "δ",
        r"\epsilon": "ε",
        r"\pi": "π",
        r"\iota": "ι",
        r"\phi": "φ",
        r"\rho": "ρ",
        r"\sum": "∑",
        r"\sqrt": "√",
        r"\lfloor": "⌊",
        r"\rfloor": "⌋",
        r"\mathcal{O}": "O",
        r"\mathcal{B}": "B",
        r"\mathcal{T}": "T",
        r"\mathcal{M}": "M",
        r"\mathbb{F}": "F",
        r"\mathbb{P}": "P",
        r"\mathbb{Q}": "Q",
        r"\mathbb{Z}": "Z",
        r"\mathrm{Ed}": "Ed",
        r"\mathrm{Mont}": "Mont",
        r"\mathrm{JQ}": "JQ",
        r"\mathrm{Hesse}": "Hesse",
        r"\mathrm{span}": "span",
        r"\mathrm{ops30}": "ops30",
        r"\mathrm{Area}": "Area",
        r"\mathrm{Vol}": "Vol",
        r"\mid": "|",
        r"$$": "",
        r"$": "",
        r"\{": "{",
        r"\}": "}",
        r"\,": " ",
        r"\;": " ",
    }
    for src, tgt in replacements.items():
        text = text.replace(src, tgt)
    escaped = html.escape(text, quote=False)
    escaped = re.sub(r"`([^`]+)`", r'<font name="DejaVu" color="#7c2d12">\1</font>', escaped)
    escaped = re.sub(r"\*\*([^*]+)\*\*", r"<b>\1</b>", escaped)
    escaped = re.sub(r"(?<!\*)\*([^*]+)\*(?!\*)", r"<i>\1</i>", escaped)
    escaped = re.sub(
        r"\[([^\]]+)\]\(([^)]+)\)", r'<link href="\2" color="#1d4ed8">\1</link>', escaped
    )
    return escaped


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
                ("LEFTPADDING", (0, 0), (-1, -1), 2.1),
                ("RIGHTPADDING", (0, 0), (-1, -1), 2.1),
                ("TOPPADDING", (0, 0), (-1, -1), 2.1),
                ("BOTTOMPADDING", (0, 0), (-1, -1), 2.1),
                (
                    "ROWBACKGROUNDS",
                    (0, 1),
                    (-1, -1),
                    [colors.white, colors.HexColor("#f1f5f9")],
                ),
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
        if not line.strip():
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
                if ridx == 1 and all(
                    re.fullmatch(r":?-{3,}:?", c or "---") for c in cells
                ):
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
                or nxt.startswith(("#", "|", "```", ">"))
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
        "NON-WEIERSTRASS-SUMMATION-MODELS-20261222 · LEAD-EXO-lattice-query-lower-bound & LEAD-ICE-curve-presentation-invariance [pcc:unverified]",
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
        title="NON-WEIERSTRASS-SUMMATION-MODELS-20261222",
        author="Isogeny Labs cryptanalysis research",
        subject="Non-Weierstrass 3-point summation polynomials, SA-19 small-root reach, and cold blind ECDLP",
    )
    frame = Frame(doc.leftMargin, doc.bottomMargin, doc.width, doc.height, id="main")
    doc.addPageTemplates([PageTemplate(id="report", frames=[frame], onPage=footer)])
    story = markdown_flow(ROOT / "REPORT.md")
    story.append(PageBreak())
    story.append(
        Paragraph(
            "Visual summary: S_3 certificate budgets, SA-19 form-lattice reach, and cold blind ECDLP [pcc:unverified]",
            H1,
        )
    )
    drawing = svg2rlg(str(SVG_OUT))
    _unify_drawing_fonts(drawing)
    scale = min(doc.width / drawing.width, 235 * mm / drawing.height)
    drawing.width *= scale
    drawing.height *= scale
    drawing.scale(scale, scale)
    story.append(drawing)
    story.append(
        Paragraph(
            "Measured 7-projection S_3 census, p62 SA-19 form-lattice recovery curves, and 16..22-bit cold blind ECDLP median ops30 [pcc:unverified].",
            CAPTION,
        )
    )
    doc.build(story)


if __name__ == "__main__":
    build_svg()
    build_pdf()
    print(
        f"SVG: {SVG_OUT} ({SVG_OUT.stat().st_size} bytes), PDF: {PDF_OUT} ({PDF_OUT.stat().st_size} bytes)"
    )
