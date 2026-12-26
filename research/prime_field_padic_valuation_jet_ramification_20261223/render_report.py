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
    p1 = meas["panel1_idea436"]
    p2 = meas["panel2_idea004"]
    p3 = meas["panel3_idea160_and_e2e"]
    rungs = p3["e2e_rungs"]

    w, h = 870, 315
    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">',
        '<rect width="100%" height="100%" fill="#f8fafc"/>',
        '<text x="435" y="19" font-family="DejaVu Sans, sans-serif" font-size="10.8" font-weight="bold" fill="#0f172a" text-anchor="middle">'
        'PADIC-VALUATION-JET-RAMIFICATION-20261223: IDEA-436 Flatness, IDEA-004 Jet Annihilation &amp; IDEA-160 / E2E ECDLP</text>',
    ]

    # Panel A (Left): Panel 1 IDEA-436 Valuation Flatness across r in {1,2,3,4,6} vs Anomalous Control
    ax0, ax1, ay0, ay1 = 44, 294, 45, 260
    lines.append(f'<rect x="{ax0}" y="{ay0}" width="{ax1-ax0}" height="{ay1-ay0}" fill="#ffffff" stroke="#cbd5e1" stroke-width="1"/>')
    lines.append(f'<text x="{(ax0+ax1)/2}" y="36" font-family="DejaVu Sans, sans-serif" font-size="8.4" font-weight="bold" fill="#1e3a8a" text-anchor="middle">A. IDEA-436 Valuation &amp; GGM Collapse (47.5k)</text>')

    def map_ay(rate: float) -> float:
        return ay1 - max(0.0, min(1.0, rate)) * (ay1 - ay0 - 20)

    for rv, lbl in [(0.0, "0%"), (0.25, "25%"), (0.50, "50%"), (0.75, "75%"), (1.0, "100%")]:
        yp = map_ay(rv)
        lines.append(f'<line x1="{ax0}" y1="{yp:.1f}" x2="{ax1}" y2="{yp:.1f}" stroke="#e2e8f0" stroke-width="0.7"/>')
        lines.append(f'<text x="{ax0-4}" y="{yp+2.5:.1f}" font-family="DejaVu Sans, sans-serif" font-size="6.8" fill="#475569" text-anchor="end">{lbl}</text>')

    bars_a = [
        ("Hensel\nExact", 1.0 - p1["torsion_lift_failures"] / p1["total_cells"], "#15803d", "100%"),
        ("Hits\ninv==r", sum(x["hit_exact_r_count"] for x in p1["precision_rows"]) / p1["total_hit_probes"], "#2563eb", "100%"),
        ("Interm.\n1<=v<r", p1["intermediate_valuations"] / p1["total_nonhit_probes"], "#b91c1c", "0%"),
        ("GGM\nMism.", p1["ggm_simulator_mismatches"] / p1["total_probes"], "#dc2626", "0%"),
        ("Anom.\n1-Q Rec", p1["anomalous_1query_recoveries"] / p1["anomalous_controls_total"], "#7c3aed", "100%"),
    ]
    cw_a = (ax1 - ax0) / len(bars_a)
    for idx, (lbl, val, col, vtxt) in enumerate(bars_a):
        cx = ax0 + (idx + 0.5) * cw_a
        yb = map_ay(val)
        bh = max(2.0, ay1 - yb)
        lines.append(f'<rect x="{cx-13:.1f}" y="{ay1-bh:.1f}" width="26" height="{bh:.1f}" fill="{col}" opacity="0.88"/>')
        lines.append(f'<text x="{cx:.1f}" y="{ay1-bh-4:.1f}" font-family="DejaVu Sans, sans-serif" font-size="6.4" font-weight="bold" fill="#0f172a" text-anchor="middle">{vtxt}</text>')
        p_lbl = lbl.split("\n")
        lines.append(f'<text x="{cx:.1f}" y="{ay1+11}" font-family="DejaVu Sans, sans-serif" font-size="6.3" fill="#1e293b" text-anchor="middle">{p_lbl[0]}</text>')
        lines.append(f'<text x="{cx:.1f}" y="{ay1+19}" font-family="DejaVu Sans, sans-serif" font-size="6.1" fill="#475569" text-anchor="middle">{p_lbl[1]}</text>')
    lines.append(f'<text x="{(ax0+ax1)/2}" y="{ay1+29}" font-family="DejaVu Sans, sans-serif" font-size="6.4" fill="#475569" text-anchor="middle">144 ord. curves x r in {{1,2,3,4,6}}; D2 |Z|=0.68</text>')

    # Panel B (Center): Panel 2 IDEA-004 Jet Orders h=1..4 + Panel 3 IDEA-160 Fiber MI vs Controls
    bx0, bx1, by0, by1 = 330, 580, 45, 260
    lines.append(f'<rect x="{bx0}" y="{by0}" width="{bx1-bx0}" height="{by1-by0}" fill="#ffffff" stroke="#cbd5e1" stroke-width="1"/>')
    lines.append(f'<text x="{(bx0+bx1)/2}" y="36" font-family="DejaVu Sans, sans-serif" font-size="8.4" font-weight="bold" fill="#1e3a8a" text-anchor="middle">B. IDEA-004 Jets (h=1..4) &amp; IDEA-160 Fibers</text>')

    def map_by(rate: float) -> float:
        return by1 - max(0.0, min(1.0, rate)) * (by1 - by0 - 20)

    for rv, lbl in [(0.0, "0%"), (0.25, "25%"), (0.50, "50%"), (0.75, "75%"), (1.0, "100%")]:
        yp = map_by(rv)
        lines.append(f'<line x1="{bx0}" y1="{yp:.1f}" x2="{bx1}" y2="{yp:.1f}" stroke="#e2e8f0" stroke-width="0.7"/>')
        lines.append(f'<text x="{bx0-4}" y="{yp+2.5:.1f}" font-family="DejaVu Sans, sans-serif" font-size="6.8" fill="#475569" text-anchor="end">{lbl}</text>')

    groups_b = [
        ("Raw Jet\nNoise", p2["raw_lift_sensitive_cells"] / p2["total_cells"], "#ea580c", "100%"),
        ("Inv Jet\nJ_h^inv!=0", p2["lift_invariant_nonzero_cells"] / p2["total_cells"], "#b91c1c", "0%"),
        ("Dual/Anom\nCtrl Rec", (p2["dual_control_recoveries"] + p1["anomalous_1query_recoveries"]) / (p2["dual_controls_total"] + p1["anomalous_controls_total"]), "#15803d", "100%"),
        ("Fiber MI\n[p]/[ell]", p3["functorial_fiber_mi_bits"], "#dc2626", "0.00b"),
        ("Lubin-Tate\nCtrl MI", p3["lubin_tate_mi_bits"], "#2563eb", "1.00b"),
    ]
    cw_b = (bx1 - bx0) / len(groups_b)
    for idx, (lbl, val, col, vtxt) in enumerate(groups_b):
        cx = bx0 + (idx + 0.5) * cw_b
        yb = map_by(val)
        bh = max(2.0, by1 - yb)
        lines.append(f'<rect x="{cx-13:.1f}" y="{by1-bh:.1f}" width="26" height="{bh:.1f}" fill="{col}" opacity="0.88"/>')
        lines.append(f'<text x="{cx:.1f}" y="{by1-bh-4:.1f}" font-family="DejaVu Sans, sans-serif" font-size="6.4" font-weight="bold" fill="#0f172a" text-anchor="middle">{vtxt}</text>')
        p_lbl = lbl.split("\n")
        lines.append(f'<text x="{cx:.1f}" y="{by1+11}" font-family="DejaVu Sans, sans-serif" font-size="6.2" fill="#1e293b" text-anchor="middle">{p_lbl[0]}</text>')
        lines.append(f'<text x="{cx:.1f}" y="{by1+19}" font-family="DejaVu Sans, sans-serif" font-size="6.0" fill="#475569" text-anchor="middle">{p_lbl[1]}</text>')
    lines.append(f'<text x="{(bx0+bx1)/2}" y="{by1+29}" font-family="DejaVu Sans, sans-serif" font-size="6.4" fill="#475569" text-anchor="middle">640 jet cells + 360 [p] + 2,560 [ell] fibers vs ctrls</text>')

    # Panel C (Right): Cold 12b..20b E2E ECDLP median ops30 (log10 in [3.0, 7.2])
    cx0, cx1, cy0, cy1 = 616, 854, 45, 260
    lines.append(f'<rect x="{cx0}" y="{cy0}" width="{cx1-cx0}" height="{cy1-cy0}" fill="#ffffff" stroke="#cbd5e1" stroke-width="1"/>')
    lines.append(f'<text x="{(cx0+cx1)/2}" y="36" font-family="DejaVu Sans, sans-serif" font-size="8.4" font-weight="bold" fill="#1e3a8a" text-anchor="middle">C. Cold 12b..20b ECDLP Median ops30 (log10)</text>')

    bits_list = [r["bits"] for r in rungs]

    def map_cx(b: int) -> float:
        return cx0 + 16 + ((b - 12) / 8.0) * (cx1 - cx0 - 32)

    def map_cy(val: float) -> float:
        lv = max(3.0, min(7.2, math.log10(max(val, 1000.0))))
        return cy1 - ((lv - 3.0) / 4.2) * (cy1 - cy0)

    for exp_v in range(3, 8):
        yp = map_cy(10 ** exp_v)
        lines.append(f'<line x1="{cx0}" y1="{yp:.1f}" x2="{cx1}" y2="{yp:.1f}" stroke="#e2e8f0" stroke-width="0.7"/>')
        lines.append(f'<text x="{cx0-4}" y="{yp+2.5:.1f}" font-family="DejaVu Sans, sans-serif" font-size="6.8" fill="#475569" text-anchor="end">10^{exp_v}</text>')
    for bv in bits_list:
        xp = map_cx(bv)
        lines.append(f'<line x1="{xp:.1f}" y1="{cy0}" x2="{xp:.1f}" y2="{cy1}" stroke="#f1f5f9" stroke-width="0.7"/>')
        lines.append(f'<text x="{xp:.1f}" y="{cy1+12}" font-family="DejaVu Sans, sans-serif" font-size="7.0" fill="#475569" text-anchor="middle">{bv}b</text>')
    lines.append(f'<text x="{(cx0+cx1)/2}" y="{cy1+25}" font-family="DejaVu Sans, sans-serif" font-size="7.2" fill="#1e293b" text-anchor="middle">Prime Ladder (480 / 480 Verified Solves)</text>')

    series_c = [
        ("median_ops30_padic", "#b91c1c", "3,0", f"padic_val_search (7.46M @ 20b, exp={p3['padic_ops_exponent']:.2f})"),
        ("median_ops30_bsgs", "#2563eb", "4,2", f"bsgs_plain (48.0k @ 20b, exp={p3['bsgs_ops_exponent']:.2f})"),
        ("median_ops30_rho", "#15803d", "3,0", "pollard_rho W=16 (27.2k @ 20b, 274x faster)"),
    ]
    for idx, (field, col, dash, lbl) in enumerate(series_c):
        pts = " ".join(f"{map_cx(r['bits']):.1f},{map_cy(r[field]):.1f}" for r in rungs)
        dash_attr = "" if dash == "3,0" else f' stroke-dasharray="{dash}"'
        lines.append(f'<polyline fill="none" stroke="{col}" stroke-width="1.9"{dash_attr} points="{pts}"/>')
        for r in rungs:
            lines.append(f'<circle cx="{map_cx(r["bits"]):.1f}" cy="{map_cy(r[field]):.1f}" r="2.3" fill="{col}"/>')
        ly = cy0 + 9 + idx * 11.0
        lines.append(f'<rect x="{cx0+5}" y="{ly-6}" width="182" height="10" fill="#ffffff" fill-opacity="0.88"/>')
        lines.append(f'<line x1="{cx0+8}" y1="{ly-1.5}" x2="{cx0+20}" y2="{ly-1.5}" stroke="{col}" stroke-width="1.9"{dash_attr}/>')
        lines.append(f'<text x="{cx0+24}" y="{ly+1}" font-family="DejaVu Sans, sans-serif" font-size="6.1" fill="#0f172a">{html.escape(lbl)}</text>')

    lines.append("</svg>\n")
    SVG_PATH.write_text("\n".join(lines), encoding="utf-8")
    assert SVG_PATH.stat().st_size < 65536, f"REPORT.svg >= 64 KiB: {SVG_PATH.stat().st_size}"


def render_pdf() -> None:
    page_w, page_h = A4
    margin = 10.0 * mm
    content_w = page_w - 2 * margin

    pdfmetrics.registerFont(TTFont("DejaVu", "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf"))
    pdfmetrics.registerFontFamily(
        "DejaVu", normal="DejaVu", bold="DejaVu", italic="DejaVu", boldItalic="DejaVu"
    )
    styles = getSampleStyleSheet()
    base = ParagraphStyle(
        "Base", parent=styles["BodyText"], fontName="DejaVu", fontSize=6.7, leading=8.7,
        spaceAfter=2.1, textColor=colors.HexColor("#172033"),
    )
    h1 = ParagraphStyle(
        "H1", parent=base, fontName="DejaVu", fontSize=10.4, leading=12.8,
        spaceBefore=1, spaceAfter=3.0, keepWithNext=True, textColor=colors.HexColor("#0f172a"),
    )
    h2 = ParagraphStyle(
        "H2", parent=base, fontName="DejaVu", fontSize=8.5, leading=10.5,
        spaceBefore=3.8, spaceAfter=2.0, keepWithNext=True, textColor=colors.HexColor("#123d68"),
    )
    small = ParagraphStyle("Small", parent=base, fontSize=5.2, leading=6.6, spaceAfter=0.8)
    caption = ParagraphStyle(
        "Caption", parent=small, alignment=TA_CENTER, textColor=colors.HexColor("#475569"),
        spaceBefore=1.5, spaceAfter=2.6,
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
                        "Figure: IDEA-436 Hensel torsion flatness and GGM collapse across 47,520 probes (Panel A), IDEA-004 jet annihilation and IDEA-160 division-fiber invariance vs positive controls (Panel B), and cold 12b..20b ECDLP ops30 scaling across 480 verified solves (Panel C) [pcc:unverified].",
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
