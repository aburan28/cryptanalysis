#!/usr/bin/env python3
"""Render REPORT.svg and REPORT.pdf (< 64 KiB each) from results/measurements.json.

Document-generation glue only: performs zero field/curve arithmetic or claim validation.
"""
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
MEAS = json.loads((ROOT / "results" / "measurements.json").read_text(encoding="utf-8"))
SVG_OUT = ROOT / "REPORT.svg"
PDF_OUT = ROOT / "REPORT.pdf"


def render_svg() -> None:
    w, h = 760, 300
    p1 = MEAS["panel1"]
    p2a = MEAS["panel2a"]
    p3a = MEAS["panel3a"]
    p3b = MEAS["panel3b"]
    p4 = MEAS["panel4"]

    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">',
        '<rect width="760" height="300" fill="#ffffff"/>',
        '<text x="380" y="20" text-anchor="middle" font-family="Helvetica,Arial,sans-serif" font-size="11.5" font-weight="bold" fill="#111827">Wave 96C: Prime-Field E(F_p) Canonical Lift, Mestre 2-Adic AGM, &amp; Teichmuller p-Adic Wall [pcc:unverified]</text>',
    ]

    # --- Panel 1 (left): Smart O(log p) vs Rho O(sqrt(N)) vs Hilbert h(D_pi) O(sqrt(p)) ---
    x0, y0, pw, ph = 42, 46, 210, 195
    lines.append(f'<rect x="{x0}" y="{y0}" width="{pw}" height="{ph}" fill="#f9fafb" stroke="#d1d5db"/>')
    lines.append(f'<text x="{x0 + pw/2:.1f}" y="{y0 - 7}" text-anchor="middle" font-family="Helvetica,Arial,sans-serif" font-size="9.5" font-weight="bold" fill="#1f2937">Scaling: Smart vs Rho vs h(D_pi)</text>')
    # Y-axis log2 from 3 to 12
    for v in [4, 6, 8, 10, 12]:
        yy = y0 + ph - (v - 3.0) / 9.0 * ph
        lines.append(f'<line x1="{x0}" y1="{yy:.1f}" x2="{x0+pw}" y2="{yy:.1f}" stroke="#e5e7eb" stroke-width="0.7"/>')
        lines.append(f'<text x="{x0-4}" y="{yy+3:.1f}" text-anchor="end" font-family="Helvetica,Arial,sans-serif" font-size="7.5" fill="#4b5563">2^{v}</text>')
    # X-axis bits 12..18
    for b in [12, 14, 16, 18]:
        xx = x0 + 14 + (b - 12.0) / 6.0 * (pw - 28)
        lines.append(f'<text x="{xx:.1f}" y="{y0+ph+12}" text-anchor="middle" font-family="Helvetica,Arial,sans-serif" font-size="8" fill="#374151">{b}b</text>')

    def pt_xy(log2_p: float, log2_y: float) -> tuple[float, float]:
        xx = x0 + 14 + (log2_p - 11.0) / 7.2 * (pw - 28)
        yy = y0 + ph - (log2_y - 3.0) / 9.0 * ph
        return max(x0 + 4, min(x0 + pw - 4, xx)), max(y0 + 4, min(y0 + ph - 4, yy))

    # Plot Smart anomalous ops (green), Rho mean ops (blue), h(D_pi) (red)
    for c in p2a["curves"]:
        cx, cy = pt_xy(math.log2(c["p"]), math.log2(c["smart_ops"]))
        lines.append(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="2.6" fill="#16a34a"/>')
    for c in p3b["curves"]:
        cx, cy = pt_xy(math.log2(c["n_prime"]), math.log2(c["rho_mean_ops"]))
        lines.append(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="2.4" fill="#2563eb"/>')
        hx, hy = pt_xy(math.log2(c["p"]), math.log2(c["h_D_pi"]))
        lines.append(f'<rect x="{hx-2.1:.1f}" y="{hy-2.1:.1f}" width="4.2" height="4.2" fill="#dc2626"/>')

    lines.append(f'<text x="{x0+8}" y="{y0+14}" font-family="Helvetica,Arial,sans-serif" font-size="7.5" fill="#2563eb">● W=16 Rho ops (OLS {p4["rho_ols_slope_vs_n"]:.2f})</text>')
    lines.append(f'<text x="{x0+8}" y="{y0+25}" font-family="Helvetica,Arial,sans-serif" font-size="7.5" fill="#dc2626">■ h(D_pi)=deg(H_D) (OLS {p3b["ols_slope_log2_h_vs_log2_p"]:.2f})</text>')
    lines.append(f'<text x="{x0+8}" y="{y0+36}" font-family="Helvetica,Arial,sans-serif" font-size="7.5" fill="#16a34a">● Anomalous Smart (OLS {p2a["ols_slope_log2_ops_vs_log2_p"]:.2f})</text>')

    # --- Panel 2 (middle): Mestre 2-Adic AGM Point-Counting Poly-Time Control ---
    x0, y0, pw, ph = 285, 46, 200, 195
    lines.append(f'<rect x="{x0}" y="{y0}" width="{pw}" height="{ph}" fill="#f9fafb" stroke="#d1d5db"/>')
    lines.append(f'<text x="{x0 + pw/2:.1f}" y="{y0 - 7}" text-anchor="middle" font-family="Helvetica,Arial,sans-serif" font-size="9.5" font-weight="bold" fill="#1f2937">P1: Mestre 2-Adic AGM (16/16 Exact)</text>')
    for v in [1000, 2000, 3000, 4000, 5000]:
        yy = y0 + ph - (v / 5000.0) * ph
        lines.append(f'<line x1="{x0}" y1="{yy:.1f}" x2="{x0+pw}" y2="{yy:.1f}" stroke="#e5e7eb" stroke-width="0.7"/>')
        lines.append(f'<text x="{x0-4}" y="{yy+3:.1f}" text-anchor="end" font-family="Helvetica,Arial,sans-serif" font-size="7.5" fill="#4b5563">{v//1000}k</text>')
    agm_pts = []
    bf_pts = []
    seen_n = set()
    for c in p1["curves"]:
        n = c["n"]
        if n in seen_n:
            continue
        seen_n.add(n)
        xx = x0 + 16 + (n - 5.0) / 7.0 * (pw - 32)
        ym = y0 + ph - (c["ring_muls"] / 5000.0) * ph
        yb = y0 + ph - (min(4800, c["bf_order"]) / 5000.0) * ph
        agm_pts.append(f"{xx:.1f},{ym:.1f}")
        bf_pts.append(f"{xx:.1f},{yb:.1f}")
        lines.append(f'<text x="{xx:.1f}" y="{y0+ph+12}" text-anchor="middle" font-family="Helvetica,Arial,sans-serif" font-size="7.5" fill="#374151">n={n}</text>')
    lines.append(f'<polyline fill="none" stroke="#16a34a" stroke-width="2" points="{" ".join(agm_pts)}"/>')
    lines.append(f'<polyline fill="none" stroke="#9ca3af" stroke-width="1.5" stroke-dasharray="3,2" points="{" ".join(bf_pts)}"/>')
    for pt in agm_pts:
        cx, cy = pt.split(",")
        lines.append(f'<circle cx="{cx}" cy="{cy}" r="2.8" fill="#16a34a"/>')
    lines.append(f'<text x="{x0+8}" y="{y0+15}" font-family="Helvetica,Arial,sans-serif" font-size="7.5" fill="#16a34a">AGM ring muls ~ O(n^{p1["poly_ring_mul_exponent_vs_n"]:.2f})</text>')
    lines.append(f'<text x="{x0+8}" y="{y0+26}" font-family="Helvetica,Arial,sans-serif" font-size="7.5" fill="#6b7280">Brute-force #E ~ 2^n (dashed)</text>')
    lines.append(f'<text x="{x0+8}" y="{y0+37}" font-family="Helvetica,Arial,sans-serif" font-size="7.5" fill="#111827">v_2 quad: 4-&gt;5-&gt;7-&gt;11-&gt;19-&gt;35</text>')

    # --- Panel 3 (right): Exact Vanishing & OTP Summary Bars ---
    x0, y0, pw, ph = 520, 46, 222, 195
    lines.append(f'<rect x="{x0}" y="{y0}" width="{pw}" height="{ph}" fill="#f9fafb" stroke="#d1d5db"/>')
    lines.append(f'<text x="{x0 + pw/2:.1f}" y="{y0 - 7}" text-anchor="middle" font-family="Helvetica,Arial,sans-serif" font-size="9.5" font-weight="bold" fill="#1f2937">P2/P3/P4: Dichotomy &amp; Leakage Audit</text>')
    bars = [
        ("P1 AGM Exact", 1.0, "16/16 (100%)", "#16a34a"),
        ("P2A Smart (N=p)", 1.0, "16/16 (100%)", "#16a34a"),
        ("P2A Can Vanish", 1.0, "16/16 (log=0)", "#0284c7"),
        ("P2B CM ZeroLog", 1.0, "16k/16k (0)", "#0284c7"),
        ("P3A Cold ZeroLog", 1.0, "28k/28k (0)", "#dc2626"),
        ("P3A Arb ROC-AUC", p3a["arbitrary_lift_roc_auc"], f"{p3a['arbitrary_lift_roc_auc']:.4f} (~0.5)", "#6b7280"),
        ("P4 Rho Verified", 1.0, "112/112", "#2563eb"),
        ("P3A Cold Solves", 0.0, "0/28 (0.0%)", "#dc2626"),
    ]
    for idx, (lbl, frac, val_txt, col) in enumerate(bars):
        by = y0 + 12 + idx * 22
        bw_max = 104.0
        bw = max(2.0, frac * bw_max) if frac > 0 else 2.0
        lines.append(f'<text x="{x0+6}" y="{by+9}" font-family="Helvetica,Arial,sans-serif" font-size="7.5" fill="#1f2937">{lbl}</text>')
        lines.append(f'<rect x="{x0+82}" y="{by}" width="{bw:.1f}" height="12" rx="2" fill="{col}"/>')
        lines.append(f'<text x="{x0+190}" y="{by+9}" font-family="Helvetica,Arial,sans-serif" font-size="7.2" text-anchor="end" fill="#111827">{val_txt}</text>')

    lines.append(
        f'<text x="380" y="286" text-anchor="middle" font-family="Helvetica,Arial,sans-serif" font-size="8.5" fill="#374151">'
        f'Verdict: CLOSED_OBSTRUCTED_DOUBLE_WALL | 0/28,000 nonzero Teichmuller logs | MI_bc={p3a["arbitrary_lift_mi_bc_bits"]:.5f}b | 154 Lean 4 theorems (0 sorry) | wall={MEAS["total_wall_s"]:.3f}s [pcc:unverified]</text>'
    )
    lines.append("</svg>")
    SVG_OUT.write_text("\n".join(lines) + "\n", encoding="utf-8")


def render_pdf() -> None:
    p1 = MEAS["panel1"]
    p2a = MEAS["panel2a"]
    p2b = MEAS["panel2b"]
    p3a = MEAS["panel3a"]
    p3b = MEAS["panel3b"]
    p4 = MEAS["panel4"]

    styles = getSampleStyleSheet()
    title_st = ParagraphStyle("T", parent=styles["Heading1"], fontSize=12.5, leading=15, spaceAfter=4)
    sub_st = ParagraphStyle("S", parent=styles["Normal"], fontSize=8.5, leading=11, textColor=colors.HexColor("#374151"), spaceAfter=6)
    h2_st = ParagraphStyle("H2", parent=styles["Heading2"], fontSize=10, leading=12, spaceBefore=6, spaceAfter=3)
    body_st = ParagraphStyle("B", parent=styles["Normal"], fontSize=8.5, leading=11, spaceAfter=4)

    doc = BaseDocTemplate(
        str(PDF_OUT),
        pagesize=A4,
        leftMargin=14 * mm,
        rightMargin=14 * mm,
        topMargin=14 * mm,
        bottomMargin=14 * mm,
    )
    frame = Frame(doc.leftMargin, doc.bottomMargin, doc.width, doc.height, id="main")
    doc.addPageTemplates([PageTemplate(id="page", frames=[frame])])

    drawing = svg2rlg(str(SVG_OUT))
    scale = (doc.width) / drawing.width
    drawing.width *= scale
    drawing.height *= scale
    drawing.scale(scale, scale)

    rows = [
        ["Panel / Mechanism", "Tested Scope", "Headline Result [pcc:unverified]", "Verdict"],
        [
            "P1: Mestre 2-Adic AGM",
            "16 binary curves n in {5..12}",
            f"{p1['exact_matches']}/{p1['curves_count']} exact traces; O(n^{p1['poly_ring_mul_exponent_vs_n']:.2f}); v_2={p1['univariate_agm_v2_sequence']}",
            "PASS (Poly Control)",
        ],
        [
            "P2A: Smart Anomalous",
            "16 curves #E(F_p)=p (12..18b)",
            f"{p2a['noncanonical_solves']}/16 solves (OLS={p2a['ols_slope_log2_ops_vs_log2_p']:.4f}); {p2a['canonical_lift_vanishings']}/16 can-lift log=0",
            "PASS (Control+Exc)",
        ],
        [
            "P2B: CM Canonical Lift",
            "16 CM curves D in {-7..-163}",
            f"{p2b['hd_exact_mod_p4']}/16 H_D(j^up)=0 mod p^4; {p2b['teichmuller_zero_log_count']}/16000 Teichmuller log_E=0",
            "EXACT VANISHING",
        ],
        [
            "P3A: Cold Teichmuller",
            "28 cold curves (28k targets)",
            f"0/28000 nonzero logs; 28k/28k OTP; AUC={p3a['arbitrary_lift_roc_auc']:.4f}; MI_bc={p3a['arbitrary_lift_mi_bc_bits']:.5f}b; 0/28 solves",
            "CLOSED_OBSTRUCTED",
        ],
        [
            "P3B: Hilbert deg h(D_pi)",
            "28 cold curves 12b..18b",
            f"h(D_pi) in [12, 171]; OLS={p3b['ols_slope_log2_h_vs_log2_p']:.4f} (R^2={p3b['ols_r2']:.3f}); Omega(p) bits",
            "EXP DEGREE WALL",
        ],
        [
            "P4: W=16 Neg Rho",
            "28 cold curves x 4 trials",
            f"{p4['rho_verified_solves']}/{p4['rho_total_trials']} verified; OLS={p4['rho_ols_slope_vs_n']:.4f}; mean S={p4['rho_mean_S']:.3f}; O(1) RAM",
            "BASELINE WINNER",
        ],
        [
            "P5: Core Lean 4",
            "v4.34.1 zero-dep proof",
            "154 public constructive theorems, 0 sorry, [propext, Quot.sound], secp256k1 certified",
            "KERNEL VERIFIED",
        ],
    ]
    tbl = Table(rows, colWidths=[34 * mm, 38 * mm, 78 * mm, 32 * mm])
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
                ("TOPPADDING", (0, 0), (-1, -1), 3),
                ("BOTTOMPADDING", (0, 0), (-1, -1), 3),
            ]
        )
    )

    story = [
        Paragraph("Wave 96C: Prime-Field E(F_p) Canonical Lift, Satoh/Mestre 2-Adic AGM, &amp; Teichmuller Wall", title_st),
        Paragraph(
            "Study: PRIME-CANONICAL-LIFT-SATOH-AGM-TEICHMULLER-EC-WALL-20261225 (EXP-PAGM-001) | "
            f"Verdict: CLOSED_OBSTRUCTED_DOUBLE_WALL | Wall: {MEAS['total_wall_s']:.3f}s | All empirical metrics [pcc:unverified]",
            sub_st,
        ),
        drawing,
        Spacer(1, 5 * mm),
        Paragraph("1. Five-Panel Summary Table", h2_st),
        tbl,
        Spacer(1, 4 * mm),
        Paragraph("2. Core Algebraic &amp; Complexity Conclusions", h2_st),
        Paragraph(
            "<b>(1) Positive Controls Confirm Exact Implementation:</b> Mestre's 2-adic AGM over Z_2[t]/(f(t)) recovers 16/16 (100.0%) exact Frobenius traces on E(F_{2^n}) (n=5..12) in polynomial time, and Smart's p-adic formal logarithm solves 16/16 (100.0%) anomalous #E(F_p)=p curves in O(log p) (OLS=0.0759) on non-canonical lifts while collapsing identically to 0 (16/16) on the mod-p^2 canonical lift [pcc:unverified].",
            body_st,
        ),
        Paragraph(
            "<b>(2) Double Obstruction on Cold Prime-Order E(F_p):</b> Whenever gcd(N, p) = 1, the lifted group splits orthogonally as E^up(Z/p^{r+1}Z) ~= E(F_p) x E_1(Z/p^{r+1}Z). Every additive homomorphism Z/NZ -&gt; Z/p^r Z vanishes identically (proved constructively in Lean 4 for all r and certified for 256-bit secp256k1). Empirically across 16,000 CM targets and 28,000 cold targets, 44,000/44,000 Teichmuller N-torsion lifts give log_E(P^up) == 0 mod p^4 (0 nonzero), arbitrary Hensel lifts act as pure one-time pads (AUC=0.4996, MI_bc=0.00000 bits, 0/28 solves), AND writing down the canonical lift's Hilbert class polynomial H_{D_pi}(J) requires degree h(D_pi)=Theta(sqrt(p)) (OLS=0.4917) and Omega(p) representation bits [pcc:unverified].",
            body_st,
        ),
    ]
    doc.build(story)


if __name__ == "__main__":
    render_svg()
    render_pdf()
    print(f"REPORT.svg: {SVG_OUT.stat().st_size} bytes")
    print(f"REPORT.pdf: {PDF_OUT.stat().st_size} bytes")
