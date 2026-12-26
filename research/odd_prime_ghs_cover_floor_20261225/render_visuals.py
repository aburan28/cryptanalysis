#!/usr/bin/env python3
"""Render REPORT.svg (< 64 KiB) and REPORT.pdf (< 64 KiB) from results/summary.json and REPORT.md.

Document-generation glue only: performs zero cryptographic computation or measurement.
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


def build_svg() -> Path:
    data = json.loads((ROOT / "results/summary.json").read_text(encoding="utf-8"))
    p2 = data["panel2"]
    pts = [(r["q"], r["rate"], r["j_genus7"], r["j_split"]) for r in p2["n7_exact_small"]]
    q11 = p2["n7_q11"]
    pts.append((11, q11["rate"], q11["j_genus7"], q11["j_split_exact"]))
    slope = p2["density_fit"]["slope_oos_5_7_11"]
    c_fit = p2["density_fit"]["mean_rate_times_q3_oos"]

    c259 = data["panel3"]["crypto_259b"]

    W, H = 780, 390
    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        '<rect width="100%" height="100%" fill="#ffffff"/>',
        '<text x="390" y="24" text-anchor="middle" font-family="sans-serif" font-size="14" font-weight="bold" fill="#0f172a">ODD-PRIME-GHS-COVER-FLOOR-20261225: n=7 Density Decay &amp; 259b M0/M1/M2 Cost</text>',
        '<text x="390" y="40" text-anchor="middle" font-family="sans-serif" font-size="10.5" fill="#475569">Exact genus-7 split-locus census (q=3,5,7,11) and charged isogeny-walk + GTTD IC vs Pollard rho [pcc:unverified]</text>',
    ]

    # Left panel: log10(rate) vs log10(q)
    lx0, ly0, lw, lh = 66, 66, 305, 255
    lines.append(f'<rect x="{lx0}" y="{ly0}" width="{lw}" height="{lh}" fill="#f8fafc" stroke="#cbd5e1" stroke-width="1"/>')
    lines.append(f'<text x="{lx0 + lw/2:.1f}" y="{ly0 - 8}" text-anchor="middle" font-family="sans-serif" font-size="11" font-weight="bold" fill="#1e293b">A. n=7 Split-Locus Genus-7 Density (Theta(q^-3))</text>')

    xmin, xmax = math.log10(2.6), math.log10(13.0)
    ymin, ymax = -2.35, -0.25

    def sx(q: float) -> float:
        return lx0 + (math.log10(q) - xmin) / (xmax - xmin) * lw

    def sy(r: float) -> float:
        return ly0 + lh - (math.log10(r) - ymin) / (ymax - ymin) * lh

    for yv, lab in [(0.5, "50%"), (0.1, "10%"), (0.03, "3%"), (0.01, "1%")]:
        yp = sy(yv)
        lines.append(f'<line x1="{lx0}" y1="{yp:.1f}" x2="{lx0+lw}" y2="{yp:.1f}" stroke="#e2e8f0" stroke-width="1"/>')
        lines.append(f'<text x="{lx0-6}" y="{yp+3.5:.1f}" text-anchor="end" font-family="sans-serif" font-size="9.5" fill="#475569">{lab}</text>')

    # Reference curve c_fit * q^-3
    ref_pts = " ".join(
        f"{sx(q):.1f},{sy(c_fit / (q**3)):.1f}" for q in [3.0, 4.0, 5.0, 7.0, 9.0, 11.0]
    )
    lines.append(f'<polyline fill="none" stroke="#94a3b8" stroke-width="1.5" stroke-dasharray="5,3" points="{ref_pts}"/>')

    obs_pts = " ".join(f"{sx(q):.1f},{sy(r):.1f}" for q, r, _, _ in pts)
    lines.append(f'<polyline fill="none" stroke="#2563eb" stroke-width="2.2" points="{obs_pts}"/>')
    for q, r, hit, tot in pts:
        xp, yp = sx(q), sy(r)
        lines.append(f'<circle cx="{xp:.1f}" cy="{yp:.1f}" r="4" fill="#1d4ed8"/>')
        lines.append(f'<text x="{xp:.1f}" y="{ly0+lh+14}" text-anchor="middle" font-family="sans-serif" font-size="9.5" fill="#334155">q={q}</text>')
        dx = 8 if q < 11 else -6
        anch = "start" if q < 11 else "end"
        dy = -8 if q != 5 else -10
        lines.append(f'<text x="{xp+dx:.1f}" y="{yp+dy:.1f}" text-anchor="{anch}" font-family="sans-serif" font-size="8.8" fill="#0f172a">{hit}/{tot} ({r*100:.2f}%)</text>')

    lines.append(f'<text x="{lx0+10}" y="{ly0+lh-24}" font-family="sans-serif" font-size="9.5" fill="#1e40af">OOS slope (q=5,7,11): {slope:.3f}</text>')
    lines.append(f'<text x="{lx0+10}" y="{ly0+lh-10}" font-family="sans-serif" font-size="9.5" fill="#475569">Dashed: {c_fit:.2f} * q^-3</text>')
    lines.append(f'<text x="{lx0 + lw/2:.1f}" y="{ly0+lh+34}" text-anchor="middle" font-family="sans-serif" font-size="10" fill="#1e293b">Base prime q (log scale)</text>')

    # Right panel: 259b M0/M1/M2 log2 bar chart
    rx0, ry0, rw, rh = 428, 66, 332, 255
    lines.append(f'<rect x="{rx0}" y="{ry0}" width="{rw}" height="{rh}" fill="#f8fafc" stroke="#cbd5e1" stroke-width="1"/>')
    lines.append(f'<text x="{rx0 + rw/2:.1f}" y="{ry0 - 8}" text-anchor="middle" font-family="sans-serif" font-size="11" font-weight="bold" fill="#1e293b">B. 259b (q=2^37, n=7) Cost Comparison (log2 ops)</text>')

    bar_rows = [
        ("Pollard Rho", c259[0]["m0_log2_ops"], c259[0]["m2_log2_txm"], "#7c3aed"),
        ("Walk + g=7 IC*", c259[2]["m0_log2_ops"], c259[2]["m2_log2_txm"], "#d97706"),
        ("Free g=7 IC*", c259[1]["m0_log2_ops"], c259[1]["m2_log2_txm"], "#0284c7"),
        ("F_p (n=1, no desc)", c259[4]["m0_log2_ops"], c259[4]["m2_log2_txm"], "#dc2626"),
    ]
    bmax = 150.0
    for tick in [0, 40, 80, 120]:
        xp = rx0 + 102 + (tick / bmax) * (rw - 118)
        lines.append(f'<line x1="{xp:.1f}" y1="{ry0}" x2="{xp:.1f}" y2="{ry0+rh}" stroke="#e2e8f0" stroke-width="1"/>')
        lines.append(f'<text x="{xp:.1f}" y="{ry0+rh+14}" text-anchor="middle" font-family="sans-serif" font-size="9" fill="#475569">{tick}b</text>')

    for idx, (label, m0, m2, col) in enumerate(bar_rows):
        by = ry0 + 24 + idx * 54
        lines.append(f'<text x="{rx0+96}" y="{by+14}" text-anchor="end" font-family="sans-serif" font-size="9.2" font-weight="bold" fill="#1e293b">{label}</text>')
        w0 = (m0 / bmax) * (rw - 118)
        w2 = (m2 / bmax) * (rw - 118)
        lines.append(f'<rect x="{rx0+102}" y="{by}" width="{w0:.1f}" height="14" fill="{col}" rx="2"/>')
        lines.append(f'<text x="{rx0+106+w0:.1f}" y="{by+10.5}" font-family="sans-serif" font-size="8.5" fill="#0f172a">M0 {m0:.1f}b</text>')
        lines.append(f'<rect x="{rx0+102}" y="{by+17}" width="{w2:.1f}" height="12" fill="{col}" fill-opacity="0.45" rx="2"/>')
        lines.append(f'<text x="{rx0+106+w2:.1f}" y="{by+26.5}" font-family="sans-serif" font-size="8.3" fill="#475569">M2 {m2:.1f}b</text>')

    lines.append(f'<text x="{rx0 + rw/2:.1f}" y="{ry0+rh+34}" text-anchor="middle" font-family="sans-serif" font-size="9" fill="#475569">*Optimistic hyperelliptic GTTD; 0% of (3,7) covers are hyperelliptic; non-split g>=193 (&gt;1250b)</text>')
    lines.append('</svg>')

    out = ROOT / "REPORT.svg"
    out.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return out


def build_pdf() -> Path:
    page_w, page_h = A4
    margin = 13 * mm
    content_w = page_w - 2 * margin
    pdfmetrics.registerFont(TTFont("DejaVu", "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf"))
    pdfmetrics.registerFontFamily(
        "DejaVu", normal="DejaVu", bold="DejaVu", italic="DejaVu", boldItalic="DejaVu"
    )
    styles = getSampleStyleSheet()
    base = ParagraphStyle(
        "Base",
        parent=styles["BodyText"],
        fontName="DejaVu",
        fontSize=8.0,
        leading=10.8,
        spaceAfter=3.8,
        textColor=colors.HexColor("#172033"),
    )
    h1 = ParagraphStyle(
        "H1", parent=base, fontSize=14.5, leading=18.2, spaceBefore=3, spaceAfter=6,
        keepWithNext=True, textColor=colors.HexColor("#0f172a"),
    )
    h2 = ParagraphStyle(
        "H2", parent=base, fontSize=11.0, leading=13.8, spaceBefore=7, spaceAfter=4,
        keepWithNext=True, textColor=colors.HexColor("#123d68"),
    )
    h3 = ParagraphStyle(
        "H3", parent=base, fontSize=9.4, leading=12.0, spaceBefore=5, spaceAfter=3,
        keepWithNext=True, textColor=colors.HexColor("#155e75"),
    )
    small = ParagraphStyle("Small", parent=base, fontSize=6.6, leading=8.4, spaceAfter=1.8)
    caption = ParagraphStyle(
        "Caption", parent=small, alignment=TA_CENTER, textColor=colors.HexColor("#475569"),
        spaceBefore=4, spaceAfter=4,
    )
    code_st = ParagraphStyle(
        "Code", parent=base, fontSize=6.7, leading=8.4, backColor=colors.HexColor("#f1f5f9"),
        leftIndent=4, rightIndent=4, borderPadding=4,
    )

    def inline(text: str) -> str:
        text = text.strip()
        for src, tgt in [
            (r"\mathbb{F}", "F"), (r"\mathbb{Z}", "Z"), (r"\mathbb{P}", "P"),
            (r"\Theta", "Θ"), (r"\Omega", "Ω"), (r"\sigma", "σ"), (r"\ell", "ℓ"),
            (r"\gcd", "gcd"), (r"\operatorname{ord}", "ord"), (r"\operatorname{PGL}", "PGL"),
            (r"\operatorname{lcm}", "lcm"), (r"\operatorname{Jac}", "Jac"),
            (r"\ge", "≥"), (r"\le", "≤"), (r"\ne", "≠"), (r"\in", "∈"), (r"\notin", "∉"),
            (r"\mid", "|"), (r"\nmid", "∤"), (r"\times", "×"), (r"\approx", "≈"),
            (r"\to", "→"), (r"\iff", "⇔"), (r"\implies", "⇒"), (r"\infty", "∞"),
            (r"\{", "{"), (r"\}", "}"), ("$", ""),
        ]:
            text = text.replace(src, tgt)
        esc = html.escape(text, quote=False)
        esc = re.sub(r"`([^`]+)`", r'<font name="DejaVu" color="#7c2d12">\1</font>', esc)
        esc = re.sub(r"\*\*([^*]+)\*\*", r"<b>\1</b>", esc)
        esc = re.sub(r"(?<!\*)\*([^*]+)\*(?!\*)", r"<i>\1</i>", esc)
        return esc

    def table_flow(rows: list[list[str]]) -> Table:
        ncols = len(rows[0])
        widths = [content_w / ncols] * ncols
        data = []
        for ridx, row in enumerate(rows):
            st = ParagraphStyle(
                f"C{ridx}", parent=small,
                textColor=colors.white if ridx == 0 else colors.HexColor("#172033"),
            )
            data.append([Paragraph(inline(cell), st) for cell in row])
        tbl = Table(data, colWidths=widths, repeatRows=1, hAlign="LEFT", splitByRow=1)
        tbl.setStyle(
            TableStyle([
                ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#1e496f")),
                ("GRID", (0, 0), (-1, -1), 0.35, colors.HexColor("#94a3b8")),
                ("VALIGN", (0, 0), (-1, -1), "TOP"),
                ("LEFTPADDING", (0, 0), (-1, -1), 2.2),
                ("RIGHTPADDING", (0, 0), (-1, -1), 2.2),
                ("TOPPADDING", (0, 0), (-1, -1), 2.2),
                ("BOTTOMPADDING", (0, 0), (-1, -1), 2.2),
                ("ROWBACKGROUNDS", (0, 1), (-1, -1), [colors.white, colors.HexColor("#f1f5f9")]),
            ])
        )
        return tbl

    lines = (ROOT / "REPORT.md").read_text(encoding="utf-8").splitlines()
    flow: list = []
    i = 0
    while i < len(lines):
        ln = lines[i]
        if not ln.strip():
            i += 1
            continue
        if ln.startswith("```"):
            i += 1
            buf = []
            while i < len(lines) and not lines[i].startswith("```"):
                buf.append(lines[i])
                i += 1
            i += 1
            flow.append(Preformatted("\n".join(buf), code_st))
            flow.append(Spacer(1, 3))
            continue
        if ln.startswith("|"):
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
            continue
        m = re.match(r"^(#{1,3})\s+(.*)", ln)
        if m:
            flow.append(Paragraph(inline(m.group(2)), {1: h1, 2: h2, 3: h3}[len(m.group(1))]))
            i += 1
            continue
        it = re.match(r"^\s*(?:[-*]|\d+\.)\s+(.*)", ln)
        if it:
            bullet = "•" if not re.match(r"^\s*\d+\.", ln) else ln.strip().split()[0]
            flow.append(Paragraph(inline(it.group(1)), base, bulletText=bullet))
            i += 1
            continue
        para = [ln.strip()]
        i += 1
        while i < len(lines):
            nxt = lines[i]
            if not nxt.strip() or nxt.startswith(("#", "|", "```")) or re.match(r"^\s*(?:[-*]|\d+\.)\s+", nxt):
                break
            para.append(nxt.strip())
            i += 1
        flow.append(Paragraph(inline(" ".join(para)), base))

    def footer(canvas, doc):
        canvas.saveState()
        canvas.setFont("DejaVu", 6.6)
        canvas.setFillColor(colors.HexColor("#64748b"))
        canvas.drawString(margin, 7 * mm, "ODD-PRIME-GHS-COVER-FLOOR-20261225 · LEAD-TRF-odd-prime-ghs-cover-floor · 2026-12-25 [pcc:unverified]")
        canvas.drawRightString(page_w - margin, 7 * mm, f"page {doc.page}")
        canvas.restoreState()

    def unify_fonts(node) -> None:
        if hasattr(node, "fontName"):
            node.fontName = "DejaVu"
        for child in getattr(node, "contents", []) or []:
            unify_fonts(child)

    out = ROOT / "REPORT.pdf"
    doc = BaseDocTemplate(
        str(out), pagesize=A4, pageCompression=1,
        leftMargin=margin, rightMargin=margin, topMargin=11 * mm, bottomMargin=12 * mm,
        title="ODD-PRIME-GHS-COVER-FLOOR-20261225",
        author="Isogeny Labs cryptanalysis research",
    )
    frame = Frame(doc.leftMargin, doc.bottomMargin, doc.width, doc.height, id="main")
    doc.addPageTemplates([PageTemplate(id="report", frames=[frame], onPage=footer)])
    flow.append(PageBreak())
    flow.append(Paragraph("Figure 1: n=7 Genus-7 Density Decay &amp; 259b M0/M1/M2 Cost Audit", h2))
    drawing = svg2rlg(str(ROOT / "REPORT.svg"))
    unify_fonts(drawing)
    scale = min(doc.width / drawing.width, 180 * mm / drawing.height)
    drawing.width *= scale
    drawing.height *= scale
    drawing.scale(scale, scale)
    flow.append(drawing)
    flow.append(
        Paragraph(
            "Exact n=7 split-locus genus-7 density across q in {3,5,7,11} and three-metric M0/M1/M2 comparison at 259b [pcc:unverified].",
            caption,
        )
    )
    doc.build(flow)
    return out


if __name__ == "__main__":
    svg = build_svg()
    print(f"Wrote {svg} ({svg.stat().st_size} bytes)")
    if (ROOT / "REPORT.md").is_file():
        pdf = build_pdf()
        print(f"Wrote {pdf} ({pdf.stat().st_size} bytes)")
