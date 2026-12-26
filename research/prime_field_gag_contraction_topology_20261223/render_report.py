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
    p1 = meas["panel1_prime_field"]
    p2 = meas["panel2_ext_field_fp3"]
    p3 = meas["panel3_cold_blind_ecdlp"]

    # Panel A categories: monolithic/chain and balanced_tree/chain cell ratios (log10 scale)
    cats = [
        ("Fp m=3\n|B|=4", "p1", 3, 4),
        ("Fp m=3\n|B|=6", "p1", 3, 6),
        ("Fp m=3\n|B|=8", "p1", 3, 8),
        ("Fp m=4\n|B|=3", "p1", 4, 3),
        ("Fp m=4\n|B|=4", "p1", 4, 4),
        ("Fp m=4\n|B|=5", "p1", 4, 5),
        ("Fp^3 n=m=3\n(Peak)", "p2_pk", 3, 0),
        ("Fp^3 n=m=3\n(Total)", "p2_tot", 3, 0),
    ]
    mono_ratios = []
    tree_ratios = []
    for _, kind, m_v, b_v in cats:
        if kind == "p1":
            rows = [r for r in p1 if r["m"] == m_v and r["fb_size"] == b_v]
            ch = sum(r["arms"]["chain"]["mean_peak_cells"] for r in rows)
            tr = sum(r["arms"]["balanced_tree"]["mean_peak_cells"] for r in rows)
            mo = sum(r["arms"]["monolithic"]["mean_peak_cells"] for r in rows)
            mono_ratios.append(mo / ch)
            tree_ratios.append(tr / ch)
        elif kind == "p2_pk":
            ch = sum(r["arms"]["chain"]["mean_peak_cells"] for r in p2)
            tr = sum(r["arms"]["balanced_tree"]["mean_peak_cells"] for r in p2)
            mo = sum(r["arms"]["monolithic"]["mean_peak_cells"] for r in p2)
            mono_ratios.append(mo / ch)
            tree_ratios.append(tr / ch)
        else:
            ch = sum(r["arms"]["chain"]["mean_total_cells"] for r in p2)
            tr = sum(r["arms"]["balanced_tree"]["mean_total_cells"] for r in p2)
            mo = sum(r["arms"]["monolithic"]["mean_total_cells"] for r in p2)
            mono_ratios.append(mo / ch)
            tree_ratios.append(tr / ch)

    primes = [307, 1009, 4099, 16381]
    dlp_series = {k: [] for k in ("gag_f4_ic_chain", "gag_f4_ic_monolithic", "cyclefree_pollard_rho", "engineered_mitm")}
    for pv in primes:
        rows = [r for r in p3 if r["p"] == pv]
        for k in dlp_series:
            dlp_series[k].append(sum(r["arms"][k]["mean_ops30"] for r in rows) / len(rows))

    w, h = 860, 325
    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">',
        '<rect width="100%" height="100%" fill="#f8fafc"/>',
        '<text x="430" y="20" font-family="DejaVu Sans, sans-serif" font-size="11.5" font-weight="bold" fill="#0f172a" text-anchor="middle">'
        'GAG-CONTRACTION-TOPOLOGY-20261223: Two-Regime F4 Matrix-Cell Crossover &amp; Cold Prime-Field Blind ECDLP Cost</text>',
    ]

    # Left panel: Two-regime F4 matrix cell ratio vs chain (log10 in [-1.2, 2.7])
    lx0, lx1, ly0, ly1 = 54, 425, 46, 268
    lines.append(f'<rect x="{lx0}" y="{ly0}" width="{lx1-lx0}" height="{ly1-ly0}" fill="#ffffff" stroke="#cbd5e1" stroke-width="1"/>')
    lines.append(f'<text x="{(lx0+lx1)/2}" y="37" font-family="DejaVu Sans, sans-serif" font-size="9.2" font-weight="bold" fill="#1e3a8a" text-anchor="middle">A. msolve F4 Matrix Cells Relative to Chain (log10 ratio)</text>')

    def map_ly(ratio_val: float) -> float:
        lv = max(-1.2, min(2.7, math.log10(max(ratio_val, 1e-3))))
        return ly1 - ((lv - (-1.2)) / 3.9) * (ly1 - ly0)

    for exp_v, lbl in [(-1.0, "0.1x"), (0.0, "1.0x"), (1.0, "10x"), (2.0, "100x"), (2.518, "330x")]:
        yp = map_ly(10 ** exp_v)
        col_grid = "#0f172a" if abs(exp_v) < 1e-6 else "#e2e8f0"
        sw = "1.1" if abs(exp_v) < 1e-6 else "0.7"
        lines.append(f'<line x1="{lx0}" y1="{yp:.1f}" x2="{lx1}" y2="{yp:.1f}" stroke="{col_grid}" stroke-width="{sw}"/>')
        lines.append(f'<text x="{lx0-4}" y="{yp+2.5:.1f}" font-family="DejaVu Sans, sans-serif" font-size="7.2" fill="#475569" text-anchor="end">{lbl}</text>')

    y_zero = map_ly(1.0)
    col_w = (lx1 - lx0) / len(cats)
    for idx, ((lbl, _, _, _), mr, tr) in enumerate(zip(cats, mono_ratios, tree_ratios)):
        cx = lx0 + (idx + 0.5) * col_w
        # balanced_tree bar
        yt = map_ly(tr)
        bt_top, bt_h = min(y_zero, yt), max(1.8, abs(yt - y_zero))
        lines.append(f'<rect x="{cx-12:.1f}" y="{bt_top:.1f}" width="10" height="{bt_h:.1f}" fill="#2563eb" opacity="0.88"/>')
        # monolithic bar
        ym = map_ly(mr)
        m_col = "#15803d" if mr < 1.0 else "#b91c1c"
        bm_top, bm_h = min(y_zero, ym), max(1.8, abs(ym - y_zero))
        lines.append(f'<rect x="{cx+1:.1f}" y="{bm_top:.1f}" width="11" height="{bm_h:.1f}" fill="{m_col}" opacity="0.90"/>')
        val_txt = f"{mr:.2f}x" if mr < 10 else f"{mr:.0f}x"
        ty = ym - 3.5 if mr >= 1.0 else ym + 8.5
        lines.append(f'<text x="{cx+6:.1f}" y="{ty:.1f}" font-family="DejaVu Sans, sans-serif" font-size="6.4" font-weight="bold" fill="{m_col}" text-anchor="middle">{val_txt}</text>')
        parts = lbl.split("\n")
        lines.append(f'<text x="{cx:.1f}" y="{ly1+11}" font-family="DejaVu Sans, sans-serif" font-size="6.7" fill="#1e293b" text-anchor="middle">{html.escape(parts[0])}</text>')
        lines.append(f'<text x="{cx:.1f}" y="{ly1+20}" font-family="DejaVu Sans, sans-serif" font-size="6.5" fill="#475569" text-anchor="middle">{html.escape(parts[1])}</text>')

    # Legend left
    lines.append(f'<rect x="{lx0+6}" y="{ly0+5}" width="236" height="33" fill="#ffffff" fill-opacity="0.90" stroke="#e2e8f0" stroke-width="0.6"/>')
    lines.append(f'<rect x="{lx0+11}" y="{ly0+10}" width="9" height="7" fill="#2563eb"/>')
    lines.append(f'<text x="{lx0+24}" y="{ly0+16}" font-family="DejaVu Sans, sans-serif" font-size="6.9" fill="#0f172a">balanced_tree / chain (0.84x..1.19x; topology-invariant #vars)</text>')
    lines.append(f'<rect x="{lx0+11}" y="{ly0+21}" width="9" height="7" fill="#b91c1c"/>')
    lines.append(f'<rect x="{lx0+21}" y="{ly0+21}" width="9" height="7" fill="#15803d"/>')
    lines.append(f'<text x="{lx0+34}" y="{ly0+27}" font-family="DejaVu Sans, sans-serif" font-size="6.9" fill="#0f172a">monolithic / chain (329x Fp m=4 vs 0.113x Fp^3 n=m=3)</text>')

    # Right panel: Cold blind ECDLP cost (mean ops30, log10 in [2.5, 9.0])
    rx0, rx1, ry0, ry1 = 482, 835, 46, 268
    lines.append(f'<rect x="{rx0}" y="{ry0}" width="{rx1-rx0}" height="{ry1-ry0}" fill="#ffffff" stroke="#cbd5e1" stroke-width="1"/>')
    lines.append(f'<text x="{(rx0+rx1)/2}" y="37" font-family="DejaVu Sans, sans-serif" font-size="9.2" font-weight="bold" fill="#1e3a8a" text-anchor="middle">B. Cold Prime-Field E(F_p) Blind ECDLP Cost (Mean ops30, log10)</text>')

    lp_min, lp_max = math.log10(307.0), math.log10(16381.0)

    def map_rx(pv: float) -> float:
        return rx0 + 16 + (math.log10(pv) - lp_min) / (lp_max - lp_min) * (rx1 - rx0 - 32)

    def map_ry(val: float) -> float:
        lv = max(2.5, min(9.1, math.log10(max(val, 100.0))))
        return ry1 - ((lv - 2.5) / 6.6) * (ry1 - ry0)

    for exp_v, lbl in [(3, "10^3"), (4, "10^4"), (5, "10^5"), (6, "10^6"), (7, "10^7"), (8, "10^8"), (9, "10^9")]:
        yp = map_ry(10 ** exp_v)
        lines.append(f'<line x1="{rx0}" y1="{yp:.1f}" x2="{rx1}" y2="{yp:.1f}" stroke="#e2e8f0" stroke-width="0.7"/>')
        lines.append(f'<text x="{rx0-5}" y="{yp+2.5:.1f}" font-family="DejaVu Sans, sans-serif" font-size="7.2" fill="#475569" text-anchor="end">{lbl}</text>')
    for pv in primes:
        xp = map_rx(pv)
        lines.append(f'<line x1="{xp:.1f}" y1="{ry0}" x2="{xp:.1f}" y2="{ry1}" stroke="#f1f5f9" stroke-width="0.7"/>')
        lines.append(f'<text x="{xp:.1f}" y="{ry1+12}" font-family="DejaVu Sans, sans-serif" font-size="7.3" fill="#475569" text-anchor="middle">{pv}</text>')
    lines.append(f'<text x="{(rx0+rx1)/2}" y="{ry1+24}" font-family="DejaVu Sans, sans-serif" font-size="8.0" fill="#1e293b" text-anchor="middle">Field Prime p (307 .. 16,381)</text>')

    right_cfg = [
        ("gag_f4_ic_chain", "#b91c1c", "3,0", "gag_f4_ic_chain (561.1M ops30 @ p=16381)"),
        ("gag_f4_ic_monolithic", "#ea580c", "4,2", "gag_f4_ic_monolithic (192.7M ops30; 6,363x > rho)"),
        ("cyclefree_pollard_rho", "#15803d", "3,0", "cyclefree_pollard_rho (30.3k ops30 @ p=16381)"),
        ("engineered_mitm", "#2563eb", "3,0", "engineered_mitm (4.41k ops30 @ p=16381)"),
    ]
    for idx, (key, col, dash, label) in enumerate(right_cfg):
        vals = dlp_series[key]
        pts = " ".join(f"{map_rx(p):.1f},{map_ry(v):.1f}" for p, v in zip(primes, vals))
        dash_attr = "" if dash == "3,0" else f' stroke-dasharray="{dash}"'
        lines.append(f'<polyline fill="none" stroke="{col}" stroke-width="1.9"{dash_attr} points="{pts}"/>')
        for p, v in zip(primes, vals):
            lines.append(f'<circle cx="{map_rx(p):.1f}" cy="{map_ry(v):.1f}" r="2.4" fill="{col}"/>')
        ry_leg = ry0 + 96 + idx * 12
        lines.append(f'<rect x="{rx0+12}" y="{ry_leg-7}" width="248" height="11" fill="#ffffff" fill-opacity="0.84"/>')
        lines.append(f'<line x1="{rx0+15}" y1="{ry_leg-2}" x2="{rx0+29}" y2="{ry_leg-2}" stroke="{col}" stroke-width="1.9"{dash_attr}/>')
        lines.append(f'<text x="{rx0+33}" y="{ry_leg+0.5}" font-family="DejaVu Sans, sans-serif" font-size="6.9" fill="#0f172a">{html.escape(label)}</text>')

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
        "Base", parent=styles["BodyText"], fontName="DejaVu", fontSize=6.8, leading=8.9,
        spaceAfter=2.3, textColor=colors.HexColor("#172033"),
    )
    h1 = ParagraphStyle(
        "H1", parent=base, fontName="DejaVu", fontSize=11.0, leading=13.5,
        spaceBefore=1, spaceAfter=3.5, keepWithNext=True, textColor=colors.HexColor("#0f172a"),
    )
    h2 = ParagraphStyle(
        "H2", parent=base, fontName="DejaVu", fontSize=8.8, leading=11.0,
        spaceBefore=4.5, spaceAfter=2.2, keepWithNext=True, textColor=colors.HexColor("#123d68"),
    )
    small = ParagraphStyle("Small", parent=base, fontSize=5.4, leading=6.8, spaceAfter=1.0)
    caption = ParagraphStyle(
        "Caption", parent=small, alignment=TA_CENTER, textColor=colors.HexColor("#475569"),
        spaceBefore=1.5, spaceAfter=3.0,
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
                        "Figure: Two-regime GAG F4 matrix-cell crossover across E(F_p) and Weil-descended E(F_{p^3}) (Panel A) and cold E(F_p) blind ECDLP cost vs MITM and Pollard rho (Panel B) [pcc:unverified].",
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
                            ("LEFTPADDING", (0, 0), (-1, -1), 2.0),
                            ("RIGHTPADDING", (0, 0), (-1, -1), 2.0),
                            ("TOPPADDING", (0, 0), (-1, -1), 1.3),
                            ("BOTTOMPADDING", (0, 0), (-1, -1), 1.3),
                        ]
                    )
                )
                story.append(tbl)
                story.append(Spacer(1, 2.2))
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
