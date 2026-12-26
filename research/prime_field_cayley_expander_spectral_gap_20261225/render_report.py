#!/usr/bin/env python3
"""Render publication-grade REPORT.svg and REPORT.pdf (< 64 KiB each) for Wave 69A."""
from __future__ import annotations

import json
import math
from pathlib import Path

from reportlab.lib import colors
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle, getSampleStyleSheet
from reportlab.lib.units import mm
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
REPO = ROOT.parent.parent
RES_PATH = REPO / "benchmarks" / "20261225-prime-cayley-expander-spectral-gap" / "results.json"
MEAS = json.loads(RES_PATH.read_text(encoding="utf-8"))
SVG_OUT = ROOT / "REPORT.svg"
PDF_OUT = ROOT / "REPORT.pdf"


def render_svg() -> None:
    w, h = 780, 300
    p2_cay = MEAS["panel2"]["cayley_by_r"]
    p2 = MEAS["panel2"]
    p1_cos = MEAS["panel1"]["coset_controls"]
    p3_rho = MEAS["panel3"]["rho_by_r"]

    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">',
        f'<rect width="{w}" height="{h}" fill="#ffffff"/>',
        '<text x="390" y="20" text-anchor="middle" font-family="Helvetica,Arial,sans-serif" font-size="11.5" font-weight="bold" fill="#111827">Wave 69A: Prime-Field E(F_p) Cayley Expander Spectral Gap, Fiedler Leakage Null, and Pollard-Rho Optimality [pcc:unverified]</text>',
    ]

    # --- Panel A (left): Exact Abelian Cayley lambda_2 & Ramanujan bound across r in {2,4,8,16,32} ---
    x0, y0, pw, ph = 46, 48, 210, 192
    lines.append(f'<rect x="{x0}" y="{y0}" width="{pw}" height="{ph}" fill="#f9fafb" stroke="#d1d5db"/>')
    lines.append(f'<text x="{x0 + pw/2:.1f}" y="{y0 - 8}" text-anchor="middle" font-family="Helvetica,Arial,sans-serif" font-size="9.5" font-weight="bold" fill="#1f2937">A: Cayley lambda_2 &amp; Mixing Collapse</text>')
    for v in [0.0, 0.25, 0.50, 0.75, 1.00]:
        yy = y0 + ph - v * ph
        lines.append(f'<line x1="{x0}" y1="{yy:.1f}" x2="{x0+pw}" y2="{yy:.1f}" stroke="#e5e7eb" stroke-width="0.7"/>')
        lines.append(f'<text x="{x0-4}" y="{yy+3:.1f}" text-anchor="end" font-family="Helvetica,Arial,sans-serif" font-size="8" fill="#4b5563">{v:.2f}</text>')
    l2_pts, ram_pts, gap_pts = [], [], []
    for idx, row in enumerate(p2_cay):
        xx = x0 + 18 + idx * ((pw - 36) / (len(p2_cay) - 1))
        y_l2 = y0 + ph - row["mean_lambda2"] * ph
        y_ram = y0 + ph - row["ramanujan_bound"] * ph
        y_gap = y0 + ph - row["mean_spectral_gap"] * ph
        l2_pts.append(f"{xx:.1f},{y_l2:.1f}")
        ram_pts.append(f"{xx:.1f},{y_ram:.1f}")
        gap_pts.append(f"{xx:.1f},{y_gap:.1f}")
        lines.append(f'<text x="{xx:.1f}" y="{y0+ph+12}" text-anchor="middle" font-family="Helvetica,Arial,sans-serif" font-size="8" fill="#374151">r={row["r"]}</text>')
        lines.append(f'<text x="{xx:.1f}" y="{y0+ph+23}" text-anchor="middle" font-family="Helvetica,Arial,sans-serif" font-size="7" fill="#6b7280">t={row["mean_t_mix_quarter"]:.0f}</text>')
    lines.append(f'<polyline fill="none" stroke="#dc2626" stroke-width="2" points="{" ".join(l2_pts)}"/>')
    lines.append(f'<polyline fill="none" stroke="#6b7280" stroke-width="1.5" stroke-dasharray="4,3" points="{" ".join(ram_pts)}"/>')
    lines.append(f'<polyline fill="none" stroke="#2563eb" stroke-width="2" points="{" ".join(gap_pts)}"/>')
    for pt in l2_pts:
        cx, cy = pt.split(",")
        lines.append(f'<circle cx="{cx}" cy="{cy}" r="3" fill="#dc2626"/>')
    for pt in gap_pts:
        cx, cy = pt.split(",")
        lines.append(f'<circle cx="{cx}" cy="{cy}" r="3" fill="#2563eb"/>')
    lines.append(f'<text x="{x0+8}" y="{y0+15}" font-family="Helvetica,Arial,sans-serif" font-size="7.5" fill="#dc2626">lambda_2: 0.992 -&gt; 0.348</text>')
    lines.append(f'<text x="{x0+8}" y="{y0+26}" font-family="Helvetica,Arial,sans-serif" font-size="7.5" fill="#2563eb">gap 1-lam2: 0.008 -&gt; 0.652</text>')
    lines.append(f'<text x="{x0+8}" y="{y0+37}" font-family="Helvetica,Arial,sans-serif" font-size="7.5" fill="#6b7280">Ramanujan 2sqrt(2r-1)/2r</text>')

    # --- Panel B (middle): Positive Controls vs Cold E(F_p) Scalar-Leakage AUC ---
    x0, y0, pw, ph = 294, 48, 210, 192
    lines.append(f'<rect x="{x0}" y="{y0}" width="{pw}" height="{ph}" fill="#f9fafb" stroke="#d1d5db"/>')
    lines.append(f'<text x="{x0 + pw/2:.1f}" y="{y0 - 8}" text-anchor="middle" font-family="Helvetica,Arial,sans-serif" font-size="9.5" font-weight="bold" fill="#1f2937">B: Controls vs Cold Fiedler Recovery</text>')
    for v in [0.0, 0.25, 0.50, 0.75, 1.00]:
        yy = y0 + ph - v * ph
        lines.append(f'<line x1="{x0}" y1="{yy:.1f}" x2="{x0+pw}" y2="{yy:.1f}" stroke="#e5e7eb" stroke-width="0.7"/>')
        lines.append(f'<text x="{x0-4}" y="{yy+3:.1f}" text-anchor="end" font-family="Helvetica,Arial,sans-serif" font-size="8" fill="#4b5563">{v:.2f}</text>')
    # Chance line at 0.50
    y50 = y0 + ph - 0.50 * ph
    lines.append(f'<line x1="{x0}" y1="{y50:.1f}" x2="{x0+pw}" y2="{y50:.1f}" stroke="#374151" stroke-width="1" stroke-dasharray="3,2"/>')
    bars = [
        ("Cyc", 1.0, "#16a34a"),
        ("Cos2", p1_cos[0]["coset_accuracy"], "#16a34a"),
        ("Cos3", p1_cos[2]["coset_accuracy"], "#16a34a"),
        ("S3 hlf", p2["s3_leak_mean_auc_half"], "#2563eb"),
        ("S3 lsb", p2["s3_leak_mean_auc_lsb"], "#2563eb"),
        ("Gx hlf", p2["gx_leak_mean_auc_half"], "#d97706"),
        ("Gx m3", p2["gx_leak_mean_auc_mod3"], "#d97706"),
    ]
    bw = 20
    gap_b = 7
    start_x = x0 + 12
    for idx, (lbl, val, col) in enumerate(bars):
        bx = start_x + idx * (bw + gap_b)
        bh = val * ph
        by = y0 + ph - bh
        lines.append(f'<rect x="{bx:.1f}" y="{by:.1f}" width="{bw}" height="{bh:.1f}" fill="{col}" opacity="0.88"/>')
        lines.append(f'<text x="{bx + bw/2:.1f}" y="{by - 3:.1f}" text-anchor="middle" font-family="Helvetica,Arial,sans-serif" font-size="7" fill="#111827">{val:.3f}</text>')
        lines.append(f'<text x="{bx + bw/2:.1f}" y="{y0 + ph + 12}" text-anchor="middle" font-family="Helvetica,Arial,sans-serif" font-size="7" fill="#374151">{lbl}</text>')
    lines.append(f'<text x="{x0 + pw/2:.1f}" y="{y0 + ph + 24}" text-anchor="middle" font-family="Helvetica,Arial,sans-serif" font-size="7" fill="#6b7280">Green: 100% pos ctrl | Blue/Amber: cold AUC ~ 0.500</text>')

    # --- Panel C (right): Live 12..18b Pollard Rho Teske Inflation vs Cayley Spectral Gap ---
    x0, y0, pw, ph = 544, 48, 214, 192
    lines.append(f'<rect x="{x0}" y="{y0}" width="{pw}" height="{ph}" fill="#f9fafb" stroke="#d1d5db"/>')
    lines.append(f'<text x="{x0 + pw/2:.1f}" y="{y0 - 8}" text-anchor="middle" font-family="Helvetica,Arial,sans-serif" font-size="9.5" font-weight="bold" fill="#1f2937">C: 12..18b Rho Teske Ratio vs Gap</text>')
    max_y = 5.5
    for v in [1.0, 2.0, 3.0, 4.0, 5.0]:
        yy = y0 + ph - (v / max_y) * ph
        lines.append(f'<line x1="{x0}" y1="{yy:.1f}" x2="{x0+pw}" y2="{yy:.1f}" stroke="#e5e7eb" stroke-width="0.7"/>')
        lines.append(f'<text x="{x0-4}" y="{yy+3:.1f}" text-anchor="end" font-family="Helvetica,Arial,sans-serif" font-size="8" fill="#4b5563">{v:.0f}x</text>')
    y1 = y0 + ph - (1.0 / max_y) * ph
    lines.append(f'<line x1="{x0}" y1="{y1:.1f}" x2="{x0+pw}" y2="{y1:.1f}" stroke="#16a34a" stroke-width="1.2" stroke-dasharray="3,2"/>')
    rho_pts = []
    for idx, row in enumerate(p3_rho):
        xx = x0 + 18 + idx * ((pw - 36) / (len(p3_rho) - 1))
        yy = y0 + ph - (row["mean_teske_ratio"] / max_y) * ph
        rho_pts.append(f"{xx:.1f},{yy:.1f}")
        lines.append(f'<text x="{xx:.1f}" y="{y0+ph+12}" text-anchor="middle" font-family="Helvetica,Arial,sans-serif" font-size="8" fill="#374151">r={row["r"]}</text>')
        lines.append(f'<text x="{xx:.1f}" y="{y0+ph+23}" text-anchor="middle" font-family="Helvetica,Arial,sans-serif" font-size="7" fill="#6b7280">g={row["mean_cayley_spectral_gap"]:.2f}</text>')
    lines.append(f'<polyline fill="none" stroke="#7c3aed" stroke-width="2.2" points="{" ".join(rho_pts)}"/>')
    for idx, pt in enumerate(rho_pts):
        cx, cy = pt.split(",")
        val = p3_rho[idx]["mean_teske_ratio"]
        lines.append(f'<circle cx="{cx}" cy="{cy}" r="3.2" fill="#7c3aed"/>')
        dy = -7 if idx > 0 else 12
        dx = 0 if idx > 0 else 18
        lines.append(f'<text x="{float(cx)+dx:.1f}" y="{float(cy)+dy:.1f}" text-anchor="middle" font-family="Helvetica,Arial,sans-serif" font-size="7.5" fill="#4c1d95">{val:.2f}x</text>')
    lines.append(f'<text x="{x0+pw-6}" y="{y1-4:.1f}" text-anchor="end" font-family="Helvetica,Arial,sans-serif" font-size="7.5" fill="#15803d">Optimal 1.00x sqrt(pi N/2)</text>')
    lines.append(f'<text x="{x0+pw-6}" y="{y0+15}" text-anchor="end" font-family="Helvetica,Arial,sans-serif" font-size="7.5" fill="#4c1d95">1920/1920 verified; slope=0.514</text>')

    lines.append('<text x="390" y="292" text-anchor="middle" font-family="Helvetica,Arial,sans-serif" font-size="7.5" fill="#6b7280">EML: 12,288/12,288 (0 violations) | Cold Fiedler max |Z| = 1.722 | Lean 4: 114 theorems, 0 sorry [pcc:unverified]</text>')
    lines.append("</svg>")
    SVG_OUT.write_text("\n".join(lines) + "\n", encoding="utf-8")


def render_pdf() -> None:
    doc = BaseDocTemplate(
        str(PDF_OUT),
        pagesize=A4,
        leftMargin=14 * mm,
        rightMargin=14 * mm,
        topMargin=14 * mm,
        bottomMargin=14 * mm,
    )
    frame = Frame(doc.leftMargin, doc.bottomMargin, doc.width, doc.height, id="normal")
    doc.addPageTemplates([PageTemplate(id="main", frames=[frame])])

    styles = getSampleStyleSheet()
    title_st = ParagraphStyle("T", parent=styles["Heading1"], fontSize=13, leading=16, spaceAfter=4)
    sub_st = ParagraphStyle("S", parent=styles["Normal"], fontSize=8.5, leading=11, textColor=colors.HexColor("#374151"), spaceAfter=6)
    h2_st = ParagraphStyle("H2", parent=styles["Heading2"], fontSize=10, leading=13, spaceBefore=6, spaceAfter=3)
    body_st = ParagraphStyle("B", parent=styles["Normal"], fontSize=8.5, leading=11.5, spaceAfter=4)

    p1 = MEAS["panel1"]
    p2 = MEAS["panel2"]
    p3 = MEAS["panel3"]

    story = [
        Paragraph("Wave 69A: Prime-Field E(F_p) Cayley Expander Spectral Gap, Fiedler Embeddings &amp; Pollard-Rho Mixing Optimality [pcc:unverified]", title_st),
        Paragraph(
            f"Study: PRIME-CAYLEY-EXPANDER-SPECTRAL-GAP-20261225 (EXP-PCES-001) | Verdict: CLOSED_OBSTRUCTED (falsifier_triggered=false) | Clean-tree wall: {MEAS['elapsed_s']:.3f} s | Lean 4: 114 theorems, 0 sorry [pcc:unverified]",
            sub_st,
        ),
    ]

    drawing = svg2rlg(str(SVG_OUT))
    scale = (doc.width) / drawing.width
    drawing.width *= scale
    drawing.height *= scale
    drawing.scale(scale, scale)
    story.append(drawing)
    story.append(Spacer(1, 5))

    story.append(Paragraph("Key Quantitative Summary [pcc:unverified]", h2_st))
    rows = [
        ["Panel / Metric", "Measured Result [pcc:unverified]", "Gate / Null Comparison"],
        ["P1A: Z/NZ Cycles (9..11b)", "3/3 exact; |circ_corr|=1.0000; order=100.0%", "err=0.00e+00 vs cos(2pi/N)"],
        ["P1B: Planted Cosets (c=2,3)", "4/4 exact; h(G)=0.040..0.059; acc=100.0%", "lam2=0.889..0.947 (low-cond)"],
        ["P2A: Cayley r=2 -> r=32", "lam2: 0.992->0.348; gap: 0.008->0.652", "t_mix: 1189.5->5.12 (232x)"],
        ["P2B: G_S3(B) vs Nulls (16 curves)", f"lam2={p2['s3_mean_lambda2']:.4f}; h={p2['s3_mean_cheeger_h']:.4f}; DFT err=0.0", f"Abelian Z={p2['s3_abelian_null_lambda2_cohort_z']:+.2f}, h Z={p2['s3_abelian_null_cheeger_cohort_z']:+.2f}"],
        ["P2C: G_S3 &amp; G_x Fiedler Leak", f"S3 corr=0.000, AUC=0.497..0.500; Gx AUC=0.500..0.502", f"max |Z_cohort|={p2['max_abs_cohort_z']:.3f} < 2.0"],
        ["P3A: Expander Mixing Lemma", f"{p3['eml_total_pairs']}/{p3['eml_total_pairs']} exact (0 std, 0 tight viol)", f"max ratio={p3['eml_max_ratio_std']:.3f} std / {p3['eml_max_ratio_tight']:.3f} tight"],
        ["P3B: 12..18b r-Adding Rho", f"{p3['rho_total_verified']}/{p3['rho_total_trials']} verified; r=2: {p3['rho_r2_teske_ratio']:.3f}x -> r=32: {p3['rho_r32_teske_ratio']:.3f}x", f"r=32 OLS slope={p3['rho_r32_ols_slope']:.4f} (Omega(sqrt(N)))"],
        ["Lean 4 Formalization (v4.34.1)", "114 theorems, 0 sorry, zero external deps", "Axioms: [propext, Quot.sound]"],
    ]
    tbl = Table(rows, colWidths=[48 * mm, 76 * mm, 58 * mm])
    tbl.setStyle(
        TableStyle(
            [
                ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#1f2937")),
                ("TEXTCOLOR", (0, 0), (-1, 0), colors.white),
                ("FONTNAME", (0, 0), (-1, 0), "Helvetica-Bold"),
                ("FONTSIZE", (0, 0), (-1, -1), 7.5),
                ("LEADING", (0, 0), (-1, -1), 9.5),
                ("GRID", (0, 0), (-1, -1), 0.4, colors.HexColor("#d1d5db")),
                ("ROWBACKGROUNDS", (0, 1), (-1, -1), [colors.white, colors.HexColor("#f9fafb")]),
                ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
                ("LEFTPADDING", (0, 0), (-1, -1), 4),
                ("RIGHTPADDING", (0, 0), (-1, -1), 4),
                ("TOPPADDING", (0, 0), (-1, -1), 3),
                ("BOTTOMPADDING", (0, 0), (-1, -1), 3),
            ]
        )
    )
    story.append(tbl)
    story.append(Spacer(1, 5))
    story.append(
        Paragraph(
            "Conclusion [pcc:unverified]: Spectral Fiedler embeddings and Cheeger conductance partitioning achieve 100.0% recovery whenever geometric or subgroup bottlenecks exist (Controls 1A and 1B), but fail completely on cold prime-order E(F_p): group-law coordinate graphs (G_S3(B), r-adding Cayley graphs) are rapid-mixing expanders bounded by the exact Expander Mixing Lemma (12,288/12,288 verified, 0 violations), while pure x-proximity communities (G_x(delta)) are completely orthogonal to discrete-log scalars (AUC = 0.500, max |Z| = 1.722). Widening the Cayley spectral gap 1 - lambda_2 across r in {2..32} drives r-adding Pollard rho Teske collision inflation down from 5.118x (r=2) to the optimal 1.012x Omega(sqrt(N)) floor (r=32, slope 0.5144) with zero sub-rho escape.",
            body_st,
        )
    )
    doc.build(story)


if __name__ == "__main__":
    render_svg()
    render_pdf()
    print(f"SVG={SVG_OUT.stat().st_size} B, PDF={PDF_OUT.stat().st_size} B")
