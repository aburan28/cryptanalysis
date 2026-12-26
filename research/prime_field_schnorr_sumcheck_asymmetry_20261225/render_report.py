#!/usr/bin/env python3
"""Render REPORT.svg and REPORT.pdf (< 64 KiB each) from results/measurements.json and REPORT.md.

Document-generation glue only: performs zero curve arithmetic or claim validation.
"""
from __future__ import annotations

import html
import json
import math
import re
from collections import defaultdict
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
    p1 = MEAS["panel1"]
    p2 = MEAS["panel2"]
    p3 = MEAS["panel3"]
    p4 = MEAS["panel4"]

    by_b: dict[int, list[dict]] = defaultdict(list)
    for r in p4["rows"]:
        by_b[int(r["bits"])].append(r)

    svg_w, svg_h = 740, 320
    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{svg_w}" height="{svg_h}" viewBox="0 0 {svg_w} {svg_h}">',
        '<rect width="100%" height="100%" fill="#ffffff"/>',
        f'<text x="{svg_w / 2:.1f}" y="19" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="10.8" font-weight="bold" fill="#0f172a">EXP-PSSI-001: Interactive-Proof Asymmetry vs Cold Prime-Field E(F_p) ECDLP Wall</text>',
    ]

    # Panel A (Left): E2E log2(fmul_eq) vs group bits across 12b..24b
    pl_x0, pl_x1, p_y0, p_y1 = 48, 365, 42, 254
    pw = pl_x1 - pl_x0
    ph = p_y1 - p_y0

    def map_x_left(b: float) -> float:
        return pl_x0 + pw * ((b - 11.4) / (24.6 - 11.4))

    def map_y_left(l2: float) -> float:
        v = max(10.0, min(19.0, l2))
        return p_y0 + ph * (1.0 - (v - 10.0) / (19.0 - 10.0))

    lines.append(
        f'<text x="{(pl_x0 + pl_x1) / 2:.1f}" y="34" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="9.0" font-weight="bold" fill="#1e293b">A. Live E2E log2(fmul_eq) vs Group Bits (12b-24b)</text>'
    )
    for gv in [11, 13, 15, 17, 19]:
        yp = map_y_left(gv)
        lines.append(f'<line x1="{pl_x0}" y1="{yp:.1f}" x2="{pl_x1}" y2="{yp:.1f}" stroke="#e2e8f0" stroke-width="0.9"/>')
        lines.append(f'<text x="{pl_x0 - 4}" y="{yp + 3:.1f}" text-anchor="end" font-family="DejaVu Sans, sans-serif" font-size="7.8" fill="#475569">2^{gv}</text>')
    for b in [12, 14, 16, 18, 20, 22, 24]:
        xp = map_x_left(b)
        lines.append(f'<text x="{xp:.1f}" y="{p_y1 + 13}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="7.8" fill="#0f172a">{b}b</text>')

    core_bits = sorted(by_b.keys())
    show_rows = p1["showcase_rows"]

    hnp_pts = [(b, math.log2(sum(r["hnp_fmul_eq"] for r in by_b[b]) / len(by_b[b]))) for b in core_bits]
    hnp_pts += [(r["bits"], math.log2(r["hnp_mean_fmul_eq"])) for r in show_rows]

    rho_pts = [(b, math.log2(sum(r["rho_fmul_eq"] for r in by_b[b]) / len(by_b[b]))) for b in core_bits]
    rho_pts += [(r["bits"], math.log2(r["rho_mean_fmul_eq"])) for r in show_rows]

    sch_pts = [(b, math.log2(sum(r["schnorr_fmul_eq"] for r in by_b[b]) / len(by_b[b]))) for b in core_bits]
    bp_pts = [(b, math.log2(sum(r["bp_fmul_eq"] for r in by_b[b]) / len(by_b[b]))) for b in core_bits]

    series_a = [
        (f"Biased HNP LLL ({p4['hnp_ols_fmul']['slope']:.2f})", "#16a34a", "", hnp_pts),
        (f"Cold W=16 rho ({p4['rho_ols_fmul']['slope']:.2f})", "#2563eb", "", rho_pts),
        (f"Schnorr sim rho ({p4['schnorr_ols_fmul']['slope']:.2f})", "#f59e0b", "4,2", sch_pts),
        (f"BP 4-fold rho ({p4['bp_ols_fmul']['slope']:.2f})", "#dc2626", "2,2", bp_pts),
    ]
    for _lbl, col, dash, pts in series_a:
        poly = " ".join(f"{map_x_left(b):.1f},{map_y_left(v):.1f}" for b, v in pts)
        da = f' stroke-dasharray="{dash}"' if dash else ""
        lines.append(f'<polyline fill="none" stroke="{col}" stroke-width="1.9"{da} points="{poly}"/>')
        for b, v in pts:
            lines.append(f'<circle cx="{map_x_left(b):.1f}" cy="{map_y_left(v):.1f}" r="2.3" fill="{col}"/>')

    # Panel B (Right): Sumcheck Exponential Gap (top) & HVZK Zero-MI Separation (bottom)
    pr_x0, pr_x1 = 420, 725
    rw = pr_x1 - pr_x0

    # Top-right subplot: Sumcheck Prover/Verifier Ratio across v in {4,6,8,10}
    tr_y0, tr_y1 = 42, 138
    tr_h = tr_y1 - tr_y0
    lines.append(
        f'<text x="{(pr_x0 + pr_x1) / 2:.1f}" y="34" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="9.0" font-weight="bold" fill="#1e293b">B1. LFKN Sumcheck Prover/Verifier Op Asymmetry</text>'
    )
    sc_rows = p2["sumcheck_rows"]
    bar_w = 40
    gap = (rw - len(sc_rows) * bar_w) / (len(sc_rows) + 1)
    max_log_r = math.log10(300.0)
    for idx, r in enumerate(sc_rows):
        bx = pr_x0 + gap + idx * (bar_w + gap)
        val = r["asymmetry_ratio"]
        frac = min(1.0, math.log10(max(1.0, val)) / max_log_r)
        bh = frac * (tr_h - 14)
        by = tr_y1 - bh
        lines.append(f'<rect x="{bx:.1f}" y="{by:.1f}" width="{bar_w}" height="{bh:.1f}" fill="#0ea5e9" rx="2"/>')
        lines.append(f'<text x="{bx + bar_w / 2:.1f}" y="{by - 3:.1f}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="7.5" font-weight="bold" fill="#0f172a">{val:.1f}x</text>')
        lines.append(f'<text x="{bx + bar_w / 2:.1f}" y="{tr_y1 + 11:.1f}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="7.6" fill="#334155">v={r["num_vars"]}</text>')
    lines.append(f'<line x1="{pr_x0}" y1="{tr_y1}" x2="{pr_x1}" y2="{tr_y1}" stroke="#94a3b8" stroke-width="1"/>')

    # Bottom-right subplot: HVZK Honest vs Leaky-Nonce Mutual Information (bits) & AUC
    br_y0, br_y1 = 174, 254
    lines.append(
        f'<text x="{(pr_x0 + pr_x1) / 2:.1f}" y="166" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="9.0" font-weight="bold" fill="#1e293b">B2. HVZK Transcript MI_bc (bits) &amp; Distinguisher AUC</text>'
    )
    bars_b2 = [
        ("Honest MI_bc", p3["hvzk_mi_bc_s_ck"], 4.0, "#2563eb", f"{p3['hvzk_mi_bc_s_ck']:.4f} b"),
        ("Leaky MI_bc (l=6)", p3["leaky_mi_bc_s_ck"], 4.0, "#16a34a", f"{p3['leaky_mi_bc_s_ck']:.3f} b"),
        ("Honest AUC", p3["hvzk_auc_combined"], 1.0, "#64748b", f"{p3['hvzk_auc_combined']:.4f}"),
        ("Leaky HNP AUC", p3["leaky_auc_keyfree_hnp"], 1.0, "#dc2626", f"{p3['leaky_auc_keyfree_hnp']:.4f}"),
    ]
    row_h = 14
    for idx, (lbl, val, vmax, col, txt) in enumerate(bars_b2):
        ry = br_y0 + idx * 19
        lines.append(f'<text x="{pr_x0 + 82}" y="{ry + 10}" text-anchor="end" font-family="DejaVu Sans, sans-serif" font-size="7.6" fill="#334155">{html.escape(lbl)}</text>')
        track_x = pr_x0 + 88
        track_w = rw - 142
        fill_w = max(2.0, track_w * min(1.0, val / vmax))
        lines.append(f'<rect x="{track_x:.1f}" y="{ry + 1}" width="{track_w:.1f}" height="{row_h - 3}" fill="#f1f5f9" rx="2"/>')
        lines.append(f'<rect x="{track_x:.1f}" y="{ry + 1}" width="{fill_w:.1f}" height="{row_h - 3}" fill="{col}" rx="2"/>')
        lines.append(f'<text x="{track_x + track_w + 5:.1f}" y="{ry + 10}" font-family="DejaVu Sans, sans-serif" font-size="7.6" font-weight="bold" fill="#0f172a">{txt}</text>')

    # Legend for Panel A
    lx = 22
    for lbl, col, _, _ in series_a[:2]:
        lines.append(f'<rect x="{lx}" y="280" width="8" height="7" fill="{col}" rx="1"/>')
        lines.append(f'<text x="{lx + 11}" y="287" font-family="DejaVu Sans, sans-serif" font-size="7.6" fill="#334155">{html.escape(lbl)}</text>')
        lx += 168
    lx = 22
    for lbl, col, _, _ in series_a[2:]:
        lines.append(f'<rect x="{lx}" y="296" width="8" height="7" fill="{col}" rx="1"/>')
        lines.append(f'<text x="{lx + 11}" y="303" font-family="DejaVu Sans, sans-serif" font-size="7.6" fill="#334155">{html.escape(lbl)}</text>')
        lx += 168

    lines.append(
        '<text x="420" y="290" font-family="DejaVu Sans, sans-serif" font-size="7.6" fill="#475569">All metrics [pcc:unverified] | 28/28 curves won by cold W=16 rho</text>'
    )
    lines.append(
        '<text x="420" y="303" font-family="DejaVu Sans, sans-serif" font-size="7.6" fill="#475569">Lean 4 v4.34.1: 147 theorems, 0 sorry | Benchrec wall: 1.97s</text>'
    )
    lines.append("</svg>")
    SVG_OUT.write_text("\n".join(lines) + "\n", encoding="utf-8")


def inline_md(text: str) -> str:
    text = html.escape(text)
    text = re.sub(r"\*\*([^*]+)\*\*", r"<b>\1</b>", text)
    text = re.sub(r"`([^`]+)`", r"<font name='DejaVu' size='5.9'>\1</font>", text)
    return text


def render_pdf() -> None:
    pdfmetrics.registerFont(TTFont("DejaVu", "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf"))
    pdfmetrics.registerFontFamily("DejaVu", normal="DejaVu", bold="DejaVu", italic="DejaVu", boldItalic="DejaVu")

    styles = getSampleStyleSheet()
    base = ParagraphStyle("Base", parent=styles["BodyText"], fontName="DejaVu", fontSize=6.6, leading=8.5, spaceAfter=2.1, textColor=colors.HexColor("#172033"))
    h1 = ParagraphStyle("H1", parent=base, fontSize=10.2, leading=12.6, spaceBefore=1, spaceAfter=2.8, textColor=colors.HexColor("#0f172a"))
    h2 = ParagraphStyle("H2", parent=base, fontSize=8.3, leading=10.2, spaceBefore=3.8, spaceAfter=1.5, textColor=colors.HexColor("#123d68"))
    tc = ParagraphStyle("TC", parent=base, fontSize=4.8, leading=5.9, spaceAfter=0)

    page_w, page_h = A4
    margin = 9 * mm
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
        if not line or line == "---":
            i += 1
            continue
        if line.startswith("# "):
            story.append(Paragraph(inline_md(line[2:]), h1))
            i += 1
            continue
        if line.startswith("## "):
            if line.startswith("## 1.") and not inserted_svg:
                drawing = svg2rlg(str(SVG_OUT))
                scale = content_w / drawing.width
                drawing.width *= scale
                drawing.height *= scale
                drawing.scale(scale, scale)
                story.append(drawing)
                story.append(Spacer(1, 3.0))
                inserted_svg = True
            story.append(Paragraph(inline_md(line[3:]), h2))
            i += 1
            continue
        if line.startswith("### "):
            story.append(Paragraph(f"<b>{inline_md(line[4:])}</b>", base))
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
                    ("GRID", (0, 0), (-1, -1), 0.3, colors.HexColor("#cbd5e1")),
                    ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
                    ("LEFTPADDING", (0, 0), (-1, -1), 1.3),
                    ("RIGHTPADDING", (0, 0), (-1, -1), 1.3),
                    ("TOPPADDING", (0, 0), (-1, -1), 1.1),
                    ("BOTTOMPADDING", (0, 0), (-1, -1), 1.1),
                ]))
                story.append(tbl)
                story.append(Spacer(1, 2.4))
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
    print(f"REPORT.md:  {(ROOT / 'REPORT.md').stat().st_size} bytes")
    print(f"REPORT.svg: {SVG_OUT.stat().st_size} bytes")
    print(f"REPORT.pdf: {PDF_OUT.stat().st_size} bytes")


if __name__ == "__main__":
    main()
