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
    w, h = 860, 310
    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">',
        '<rect width="100%" height="100%" fill="#f8fafc"/>',
        '<text x="430" y="19" font-family="DejaVu Sans, sans-serif" font-size="11.0" font-weight="bold" fill="#0f172a" text-anchor="middle">'
        'EXT-LEVEL3-GLUING-KUHN-DESCENT-20261223: Non-Ciani Census (91.5%) &amp; Cold ops30 Scaling Across F_p, F_{q^2}, F_{q^3}</text>',
    ]

    # Left panel: 3-Stratum Ordinary Curve Census (4,096 curves) + Universal Kuhn 100% line
    lx0, lx1, ly0, ly1 = 48, 368, 44, 258
    lines.append(f'<rect x="{lx0}" y="{ly0}" width="{lx1-lx0}" height="{ly1-ly0}" fill="#ffffff" stroke="#cbd5e1" stroke-width="1"/>')
    lines.append(f'<text x="{(lx0+lx1)/2}" y="36" font-family="DejaVu Sans, sans-serif" font-size="9.0" font-weight="bold" fill="#1e3a8a" text-anchor="middle">A. 3-Stratum Census (4,096 Curves) vs Kuhn 100%</text>')

    for pct in [0, 25, 50, 75, 100]:
        yp = ly1 - (pct / 100.0) * (ly1 - ly0 - 16)
        col = "#15803d" if pct == 100 else "#e2e8f0"
        dash = ' stroke-dasharray="4,2"' if pct == 100 else ""
        lines.append(f'<line x1="{lx0}" y1="{yp:.1f}" x2="{lx1}" y2="{yp:.1f}" stroke="{col}" stroke-width="0.9"{dash}/>')
        lines.append(f'<text x="{lx0-5}" y="{yp+2.6:.1f}" font-family="DejaVu Sans, sans-serif" font-size="7.2" fill="#475569" text-anchor="end">{pct}%</text>')

    fams = [("Fp", "F_p (14-20b)"), ("Fq2", "F_{q^2} (q=43-307)"), ("Fq3", "F_{q^3} (q=17-79)"), ("ALL", "Total (4,096)")]
    slot_w = (lx1 - lx0) / 4.0
    bar_scale = ly1 - ly0 - 16
    for idx, (fk, flbl) in enumerate(fams):
        rows = meas["part_b_census"] if fk == "ALL" else [r for r in meas["part_b_census"] if r["field_family"] == fk]
        tot = sum(r["scanned"] for r in rows)
        p_s3 = 100.0 * sum(r["s3_ciani_square"] for r in rows) / tot
        p_s1 = 100.0 * sum(r["s1_non_ciani_trace3"] for r in rows) / tot
        p_s2 = 100.0 * sum(r["s2_non_ciani_notrace3"] for r in rows) / tot

        cx = lx0 + (idx + 0.5) * slot_w
        bw = 38.0
        h3 = (p_s3 / 100.0) * bar_scale
        h1 = (p_s1 / 100.0) * bar_scale
        h2 = (p_s2 / 100.0) * bar_scale
        y3 = ly1 - h3
        y1 = y3 - h1
        y2 = y1 - h2
        lines.append(f'<rect x="{cx-bw/2:.1f}" y="{y3:.1f}" width="{bw}" height="{h3:.1f}" fill="#16a34a"/>')
        lines.append(f'<rect x="{cx-bw/2:.1f}" y="{y1:.1f}" width="{bw}" height="{h1:.1f}" fill="#2563eb"/>')
        lines.append(f'<rect x="{cx-bw/2:.1f}" y="{y2:.1f}" width="{bw}" height="{h2:.1f}" fill="#9333ea"/>')
        lines.append(f'<text x="{cx:.1f}" y="{y3+h3/2+2.2:.1f}" font-family="DejaVu Sans, sans-serif" font-size="6.3" font-weight="bold" fill="#ffffff" text-anchor="middle">{p_s3:.1f}%</text>')
        lines.append(f'<text x="{cx:.1f}" y="{y1+h1/2+2.2:.1f}" font-family="DejaVu Sans, sans-serif" font-size="6.5" font-weight="bold" fill="#ffffff" text-anchor="middle">{p_s1:.1f}%</text>')
        lines.append(f'<text x="{cx:.1f}" y="{y2+h2/2+2.2:.1f}" font-family="DejaVu Sans, sans-serif" font-size="6.5" font-weight="bold" fill="#ffffff" text-anchor="middle">{p_s2:.1f}%</text>')
        lines.append(f'<text x="{cx:.1f}" y="{ly1+12}" font-family="DejaVu Sans, sans-serif" font-size="6.9" fill="#1e293b" text-anchor="middle">{html.escape(flbl)}</text>')

    # Legend under Panel A
    leg_items = [
        ("#9333ea", "S2: Non-Ciani & 3 !| t_E (64.3%, Kuhn covers)"),
        ("#2563eb", "S1: Non-Ciani & 3 | t_E (27.1%, (3,3) + Kuhn)"),
        ("#16a34a", "S3: C_1-Square Ciani / (2,2) Glued (8.5%)"),
    ]
    for li, (lcol, ltxt) in enumerate(leg_items):
        yy = ly1 + 23 + li * 9.5
        lines.append(f'<rect x="{lx0+4}" y="{yy-6.5:.1f}" width="8" height="6.5" fill="{lcol}"/>')
        lines.append(f'<text x="{lx0+16}" y="{yy-0.8:.1f}" font-family="DejaVu Sans, sans-serif" font-size="6.7" fill="#0f172a">{html.escape(ltxt)}</text>')

    # Right panel: Log10(cold ops30) vs Log2(r) across F_p and F_{q^2}
    rx0, rx1, ry0, ry1 = 418, 842, 44, 258
    lines.append(f'<rect x="{rx0}" y="{ry0}" width="{rx1-rx0}" height="{ry1-ry0}" fill="#ffffff" stroke="#cbd5e1" stroke-width="1"/>')
    lines.append(f'<text x="{(rx0+rx1)/2}" y="36" font-family="DejaVu Sans, sans-serif" font-size="9.0" font-weight="bold" fill="#1e3a8a" text-anchor="middle">B. Cold log10(ops30) vs log2(r): CRR Conservation vs Weil Descent</text>')

    def map_rx(log2_r: float) -> float:
        return rx0 + ((log2_r - 9.8) / (17.5 - 9.8)) * (rx1 - rx0)

    def map_ry(log10_ops: float) -> float:
        cl = min(max(log10_ops, 4.0), 9.0)
        return ry1 - ((cl - 4.0) / 5.0) * (ry1 - ry0)

    for lv in [4, 5, 6, 7, 8, 9]:
        yp = map_ry(float(lv))
        lines.append(f'<line x1="{rx0}" y1="{yp:.1f}" x2="{rx1}" y2="{yp:.1f}" stroke="#e2e8f0" stroke-width="0.7"/>')
        lines.append(f'<text x="{rx0-5}" y="{yp+2.6:.1f}" font-family="DejaVu Sans, sans-serif" font-size="7.1" fill="#475569" text-anchor="end">10^{lv}</text>')
    for bv in [10, 12, 14, 16, 17]:
        xp = map_rx(float(bv))
        lines.append(f'<line x1="{xp:.1f}" y1="{ry0}" x2="{xp:.1f}" y2="{ry1}" stroke="#f1f5f9" stroke-width="0.7"/>')
        lines.append(f'<text x="{xp:.1f}" y="{ry1+12}" font-family="DejaVu Sans, sans-serif" font-size="7.1" fill="#475569" text-anchor="middle">2^{bv}</text>')
    lines.append(f'<text x="{(rx0+rx1)/2}" y="{ry1+24}" font-family="DejaVu Sans, sans-serif" font-size="7.6" fill="#1e293b" text-anchor="middle">Subgroup Order r (log2 scale; transfers_to_prime_field_fp: false)</text>')

    def extract_series(levels: list[str], arm: str) -> list[tuple[float, float]]:
        pts = []
        for lv in levels:
            rows = [r for r in meas["part_c_benchmarks"] if r["level"] == lv]
            sub = [a["ops30"] for r in rows for a in r["arms"] if a["arm"] == arm and a["executed_e2e"]]
            if sub:
                mr = sum(r["r"] for r in rows) / len(rows)
                gm = math.exp(sum(math.log(v) for v in sub) / len(sub))
                pts.append((math.log2(mr), math.log10(gm)))
        return pts

    fp_lvls = ["Fp_14b_p16381", "Fp_16b_p65521", "Fp_18b_p262111"]
    fq2_lvls = ["Fq2_q43", "Fq2_q67", "Fq2_q103", "Fq2_q151", "Fq2_q211", "Fq2_q307"]

    series = [
        (extract_series(fp_lvls, "kuhn3_coset_2lp_2core"), "#dc2626", "", "F_p Kuhn3 Coset 2LP (slope 1.26, 3552x > rho @18b)"),
        (extract_series(fq2_lvls, "kuhn3_coset_2lp_2core"), "#ea580c", "4,2", "F_{q^2} Kuhn3 Coset 2LP (slope 1.09, no F_q descent)"),
        (extract_series(fq2_lvls, "native_mitm_ic"), "#2563eb", "", "F_{q^2} Native S_3 (2+1) MITM (405x faster than Kuhn3)"),
        (extract_series(fq2_lvls, "glued_2torsion_ic"), "#16a34a", "", "F_{q^2} S3 Conj-(2,2) Weil Descent (slope 0.29 in r)"),
        (extract_series(fq2_lvls, "cyclefree_pollard_rho"), "#475569", "2,2", "W=16 Cycle-Free Pollard rho (O(sqrt(r)) baseline)"),
    ]

    for idx, (pts, col, dash, lbl) in enumerate(series):
        pstr = " ".join(f"{map_rx(x):.1f},{map_ry(y):.1f}" for x, y in pts)
        da = f' stroke-dasharray="{dash}"' if dash else ""
        lines.append(f'<polyline fill="none" stroke="{col}" stroke-width="1.8"{da} points="{pstr}"/>')
        for x, y in pts:
            lines.append(f'<circle cx="{map_rx(x):.1f}" cy="{map_ry(y):.1f}" r="2.3" fill="{col}"/>')
        ly = ry0 + 12 + idx * 10.2
        lines.append(f'<rect x="{rx0+6}" y="{ly-7:.1f}" width="256" height="9.8" fill="#ffffff" fill-opacity="0.88"/>')
        lines.append(f'<line x1="{rx0+8}" y1="{ly-2.2:.1f}" x2="{rx0+21}" y2="{ly-2.2:.1f}" stroke="{col}" stroke-width="1.8"{da}/>')
        lines.append(f'<text x="{rx0+25}" y="{ly+0.3:.1f}" font-family="DejaVu Sans, sans-serif" font-size="6.7" fill="#0f172a">{html.escape(lbl)}</text>')

    # Part A verification badge at bottom-right
    lines.append(f'<rect x="{rx0+86}" y="{ry1-22}" width="330" height="17" rx="3" fill="#ecfdf5" stroke="#86efac" stroke-width="0.8"/>')
    lines.append(f'<text x="{rx0+251}" y="{ry1-11}" font-family="DejaVu Sans, sans-serif" font-size="6.8" font-weight="bold" fill="#166534" text-anchor="middle">'
                 'Part A phi_*: 3,840/3,840 hom | 2,400/2,400 [3]P | 306/306 [k]P==Q | 29 Lean thms</text>')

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
        "Base", parent=styles["BodyText"], fontName="DejaVu", fontSize=6.6, leading=8.5,
        spaceAfter=2.2, textColor=colors.HexColor("#172033"),
    )
    h1 = ParagraphStyle(
        "H1", parent=base, fontName="DejaVu", fontSize=10.2, leading=12.6,
        spaceBefore=1, spaceAfter=3.2, keepWithNext=True, textColor=colors.HexColor("#0f172a"),
    )
    h2 = ParagraphStyle(
        "H2", parent=base, fontName="DejaVu", fontSize=8.5, leading=10.6,
        spaceBefore=4.0, spaceAfter=2.0, keepWithNext=True, textColor=colors.HexColor("#123d68"),
    )
    small = ParagraphStyle("Small", parent=base, fontSize=5.2, leading=6.5, spaceAfter=0.9)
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
                story.append(Spacer(1, 2))
                story.append(drawing)
                story.append(
                    Paragraph(
                        "Figure: 3-stratum Ciani complement census across 4,096 curves (Panel A) and cold log10(ops30) scaling across F_p and F_{q^2} demonstrating CRR conservation vs Weil descent (Panel B) [pcc:unverified].",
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
                if ncols == 7:
                    col_widths = [
                        content_w * 0.14,
                        content_w * 0.08,
                        content_w * 0.13,
                        content_w * 0.14,
                        content_w * 0.13,
                        content_w * 0.19,
                        content_w * 0.19,
                    ]
                elif ncols == 6:
                    col_widths = [
                        content_w * 0.13,
                        content_w * 0.08,
                        content_w * 0.26,
                        content_w * 0.17,
                        content_w * 0.19,
                        content_w * 0.17,
                    ]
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
    sz = PDF_PATH.stat().st_size
    print(f"Wrote {SVG_PATH} ({SVG_PATH.stat().st_size} B) and {PDF_PATH} ({sz} B)")
    assert sz < 65536, f"REPORT.pdf exceeds 64 KiB: {sz}"


def main() -> None:
    meas = json.loads(MEAS_PATH.read_text(encoding="utf-8"))
    generate_svg(meas)
    render_pdf()


if __name__ == "__main__":
    main()
