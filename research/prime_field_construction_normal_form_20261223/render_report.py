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
    bits = [8, 10, 12, 14, 16, 18, 20, 22, 24, 26, 28]
    rows = meas["part_b_estimator_bias"]["model_stream_rows"]
    aggs = meas["part_b_estimator_bias"]["estimator_aggregates"]

    def avg_curve(mid: str) -> list[float]:
        sub = [r["curve_mean_ops_8_to_28b"] for r in rows if r["model_id"] == mid]
        return [sum(s[i] for s in sub) / len(sub) for i in range(11)]

    # Local 2-point log-log slopes across consecutive bit pairs (10..28b) showing exact bias & turnover!
    primes = [251, 1021, 4093, 16381, 65521, 262139, 1048573, 4194301, 16777213, 67108859, 268435399]
    mid_bits = [0.5 * (bits[i] + bits[i + 1]) for i in range(10)]

    def local_slopes(curve: list[float]) -> list[float]:
        out = []
        for i in range(10):
            dlny = math.log(curve[i + 1]) - math.log(curve[i])
            dlnp = math.log(primes[i + 1]) - math.log(primes[i])
            out.append(dlny / dlnp)
        return out

    s_m1 = local_slopes(avg_curve("M1_pure_pollard_rho"))
    s_m2 = local_slopes(avg_curve("M2_cold_setup_rho_w16_r32"))
    s_m4 = local_slopes(avg_curve("M4_m5_mitm_turnover"))
    s_m6 = local_slopes(avg_curve("M6_planted_subrho_gttd_040"))

    w, h = 860, 315
    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">',
        '<rect width="100%" height="100%" fill="#f8fafc"/>',
        '<text x="430" y="20" font-family="DejaVu Sans, sans-serif" font-size="11.5" font-weight="bold" fill="#0f172a" text-anchor="middle">'
        'CONSTRUCTION-NORMAL-FORM-BIAS-20261223: 8..28b Local Slope Turnover &amp; Estimator False-Sub-Rho / RMSE Audit (64 -&gt; 19 NFs)</text>',
    ]

    # Left panel: Local log-log slope vs bit length (9..27b)
    lx0, lx1, ly0, ly1 = 54, 420, 44, 266
    lines.append(f'<rect x="{lx0}" y="{ly0}" width="{lx1-lx0}" height="{ly1-ly0}" fill="#ffffff" stroke="#cbd5e1" stroke-width="1"/>')
    lines.append(f'<text x="{(lx0+lx1)/2}" y="36" font-family="DejaVu Sans, sans-serif" font-size="9.2" font-weight="bold" fill="#1e3a8a" text-anchor="middle">A. Local Log-Log Slope vs Bit-Length (Setup &amp; Turnover Bias)</text>')

    def map_lx(b: float) -> float:
        return lx0 + (b - 8.5) / (27.5 - 8.5) * (lx1 - lx0)

    def map_ly(sl: float) -> float:
        clamped = min(max(sl, 0.05), 0.65)
        return ly1 - ((clamped - 0.05) / 0.60) * (ly1 - ly0)

    # Sub-rho threshold line 0.48
    y_gate = map_ly(0.48)
    lines.append(f'<line x1="{lx0}" y1="{y_gate:.1f}" x2="{lx1}" y2="{y_gate:.1f}" stroke="#dc2626" stroke-width="1.1" stroke-dasharray="4,2"/>')
    lines.append(f'<text x="{lx1-4}" y="{y_gate-3:.1f}" font-family="DejaVu Sans, sans-serif" font-size="7.0" fill="#dc2626" text-anchor="end">sub-rho flag gate (0.48)</text>')

    for yv in [0.10, 0.20, 0.30, 0.40, 0.50, 0.60]:
        yp = map_ly(yv)
        lines.append(f'<line x1="{lx0}" y1="{yp:.1f}" x2="{lx1}" y2="{yp:.1f}" stroke="#e2e8f0" stroke-width="0.7"/>')
        lines.append(f'<text x="{lx0-5}" y="{yp+2.8:.1f}" font-family="DejaVu Sans, sans-serif" font-size="7.3" fill="#475569" text-anchor="end">{yv:.2f}</text>')
    for bv in [10, 14, 18, 22, 26]:
        xp = map_lx(bv)
        lines.append(f'<line x1="{xp:.1f}" y1="{ly0}" x2="{xp:.1f}" y2="{ly1}" stroke="#f1f5f9" stroke-width="0.7"/>')
        lines.append(f'<text x="{xp:.1f}" y="{ly1+12}" font-family="DejaVu Sans, sans-serif" font-size="7.3" fill="#475569" text-anchor="middle">{bv}b</text>')
    lines.append(f'<text x="{(lx0+lx1)/2}" y="{ly1+25}" font-family="DejaVu Sans, sans-serif" font-size="8.0" fill="#1e293b" text-anchor="middle">Prime Bit-Length Window (8 .. 28 bits)</text>')

    series_left = [
        (s_m1, "#15803d", "3,0", "M1 pure Pollard rho (true 0.500 -> flat ~0.50)"),
        (s_m4, "#7c3aed", "3,0", "M4 m=5 (3+2) MITM (true 0.600: 0.415 @ 12-20b -> >0.52)"),
        (s_m2, "#b91c1c", "3,0", "M2 cold W=16,R=32 rho (true 0.500: 0.194 @ 12-20b)"),
        (s_m6, "#0284c7", "4,2", "M6 planted sub-rho GTTD (true 0.400 -> 100% cert)"),
    ]
    for idx, (vals, col, dash, label) in enumerate(series_left):
        pts = " ".join(f"{map_lx(b):.1f},{map_ly(v):.1f}" for b, v in zip(mid_bits, vals))
        dash_attr = "" if dash == "3,0" else f' stroke-dasharray="{dash}"'
        lines.append(f'<polyline fill="none" stroke="{col}" stroke-width="1.8"{dash_attr} points="{pts}"/>')
        for b, v in zip(mid_bits, vals):
            lines.append(f'<circle cx="{map_lx(b):.1f}" cy="{map_ly(v):.1f}" r="2.2" fill="{col}"/>')
        ly_leg = ly1 - 44 + idx * 10.8
        lines.append(f'<rect x="{lx0+6}" y="{ly_leg-7}" width="248" height="10.2" fill="#ffffff" fill-opacity="0.86"/>')
        lines.append(f'<line x1="{lx0+8}" y1="{ly_leg-2}" x2="{lx0+21}" y2="{ly_leg-2}" stroke="{col}" stroke-width="1.8"{dash_attr}/>')
        lines.append(f'<text x="{lx0+25}" y="{ly_leg+0.5}" font-family="DejaVu Sans, sans-serif" font-size="6.9" fill="#0f172a">{html.escape(label)}</text>')

    # Right panel: Estimator False-Sub-Rho Rate (%) & Pooled RMSE comparison + Part A Quotient badge
    rx0, rx1, ry0, ry1 = 472, 836, 44, 266
    lines.append(f'<rect x="{rx0}" y="{ry0}" width="{rx1-rx0}" height="{ry1-ry0}" fill="#ffffff" stroke="#cbd5e1" stroke-width="1"/>')
    lines.append(f'<text x="{(rx0+rx1)/2}" y="36" font-family="DejaVu Sans, sans-serif" font-size="9.2" font-weight="bold" fill="#1e3a8a" text-anchor="middle">B. Estimator False-Sub-Rho Rate (%) &amp; Pooled RMSE (x100)</text>')

    for pct in [0, 25, 50, 75, 100]:
        yp = ry1 - (pct / 100.0) * (ry1 - ry0 - 18)
        col_g = "#dc2626" if pct == 25 else "#e2e8f0"
        dash_g = ' stroke-dasharray="3,2"' if pct == 25 else ""
        lines.append(f'<line x1="{rx0}" y1="{yp:.1f}" x2="{rx1}" y2="{yp:.1f}" stroke="{col_g}" stroke-width="0.8"{dash_g}/>')
        lines.append(f'<text x="{rx0-5}" y="{yp+2.8:.1f}" font-family="DejaVu Sans, sans-serif" font-size="7.3" fill="#475569" text-anchor="end">{pct}%</text>')

    short_labels = ["Single-Cell (20b)", "Narrow-OLS (12-20b)", "Top-Diff (24-28b)", "AICc-Debiased"]
    bar_h_scale = ry1 - ry0 - 18
    slot_w = (rx1 - rx0) / 4.0
    for idx, agg in enumerate(aggs):
        cx = rx0 + (idx + 0.5) * slot_w
        fp_pct = 100.0 * agg["false_subrho_rate_additive_ge050"]
        rmse_100 = 100.0 * agg["pooled_rmse_all_models"] * 4.0  # scale 0.25 -> 100%

        bh_fp = (fp_pct / 100.0) * bar_h_scale
        bh_rm = min(rmse_100 / 100.0, 1.0) * bar_h_scale
        fp_col = "#16a34a" if fp_pct == 0.0 else "#dc2626"
        lines.append(f'<rect x="{cx-22:.1f}" y="{ry1-bh_fp:.1f}" width="19" height="{max(bh_fp,1.5):.1f}" fill="{fp_col}"/>')
        lines.append(f'<rect x="{cx+2:.1f}" y="{ry1-bh_rm:.1f}" width="19" height="{bh_rm:.1f}" fill="#3b82f6"/>')

        lines.append(f'<text x="{cx-12.5:.1f}" y="{ry1-bh_fp-3:.1f}" font-family="DejaVu Sans, sans-serif" font-size="6.8" font-weight="bold" fill="{fp_col}" text-anchor="middle">{fp_pct:.1f}%</text>')
        lines.append(f'<text x="{cx+11.5:.1f}" y="{ry1-bh_rm-3:.1f}" font-family="DejaVu Sans, sans-serif" font-size="6.6" fill="#1d4ed8" text-anchor="middle">{agg["pooled_rmse_all_models"]:.3f}</text>')
        lines.append(f'<text x="{cx:.1f}" y="{ry1+12}" font-family="DejaVu Sans, sans-serif" font-size="7.0" fill="#1e293b" text-anchor="middle">{short_labels[idx]}</text>')

    # Legend + Part A badge at top of right panel
    lines.append(f'<rect x="{rx0+8}" y="{ry0+6}" width="346" height="28" rx="3" fill="#f1f5f9" stroke="#cbd5e1" stroke-width="0.7"/>')
    lines.append(f'<rect x="{rx0+14}" y="{ry0+11}" width="9" height="7" fill="#dc2626"/>')
    lines.append(f'<text x="{rx0+26}" y="{ry0+17.5}" font-family="DejaVu Sans, sans-serif" font-size="6.9" fill="#0f172a">False Sub-Rho % (additive alpha&gt;=0.50; 25% gate)</text>')
    lines.append(f'<rect x="{rx0+210}" y="{ry0+11}" width="9" height="7" fill="#3b82f6"/>')
    lines.append(f'<text x="{rx0+222}" y="{ry0+17.5}" font-family="DejaVu Sans, sans-serif" font-size="6.9" fill="#0f172a">Pooled RMSE (bar=400x)</text>')
    lines.append(f'<text x="{rx0+14}" y="{ry0+29.5}" font-family="DejaVu Sans, sans-serif" font-size="7.0" font-weight="bold" fill="#15803d">Part A NF(sys): 64 proposals -&gt; 19 canonical classes (3.37x, 0/1,408 mismatches) | M6 0.40 TP: 32/32 (100%)</text>')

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
        "Base", parent=styles["BodyText"], fontName="DejaVu", fontSize=6.8, leading=8.8,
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
    small = ParagraphStyle("Small", parent=base, fontSize=5.3, leading=6.7, spaceAfter=1.0)
    caption = ParagraphStyle(
        "Caption", parent=small, alignment=TA_CENTER, textColor=colors.HexColor("#475569"),
        spaceBefore=1.2, spaceAfter=3.0,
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
                        "Figure: Local log-log slope turnover across 8..28 bits (Panel A) and false-sub-rho rate / RMSE across all 4 estimators plus 64 -> 19 NF quotient audit (Panel B) [pcc:unverified].",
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
                if ncols == 6 and "Canonical 7-Tuple" in md_lines[i - len(rows) - 1]:
                    col_widths = [
                        content_w * 0.07,
                        content_w * 0.30,
                        content_w * 0.12,
                        content_w * 0.28,
                        content_w * 0.10,
                        content_w * 0.13,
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
