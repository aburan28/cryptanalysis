#!/usr/bin/env python3
"""Render REPORT.svg and REPORT.pdf (< 64 KiB each) from results/measurements.json.

Document-generation glue only: performs zero field arithmetic or claim validation.
"""
from __future__ import annotations

import html
import json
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
    pricing = MEAS["panel4_pricing_rows"]
    sat_sum = MEAS["panel3_sat_rung_summaries"]

    svg_w, svg_h = 740, 325
    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{svg_w}" height="{svg_h}" viewBox="0 0 {svg_w} {svg_h}">',
        '<rect width="100%" height="100%" fill="#ffffff"/>',
        f'<text x="{svg_w / 2:.1f}" y="18" text-anchor="middle" font-family="Helvetica, sans-serif" font-size="10.8" font-weight="bold" fill="#0f172a">LEAD-ICB-oakley-quintic-tower: Direct n=5 (S6/S6_red/SAT) vs GHS Genus-16 &amp; Rho [pcc:unverified]</text>',
    ]

    # Panel A: Three-Metric Margins vs GHS Genus-16 on Oakley Group 3 (155b) & Group 4 (185b)
    ax0, ax1, ay0, ay1 = 50, 368, 42, 248
    aw, ah = ax1 - ax0, ay1 - ay0

    def map_y_a(mg: float) -> float:
        v = max(-50.0, min(15.0, mg))
        return ay0 + ah * (1.0 - (v - (-50.0)) / (15.0 - (-50.0)))

    lines.append(
        f'<text x="{(ax0 + ax1) / 2:.1f}" y="34" text-anchor="middle" font-family="Helvetica, sans-serif" font-size="8.6" font-weight="bold" fill="#1e293b">A. Oakley G3/G4 Cost Margins vs GHS (+ = Direct n=5 wins)</text>'
    )
    for gv in [-50, -40, -30, -20, -10, 0, 10]:
        yp = map_y_a(gv)
        col = "#0f172a" if gv == 0 else "#e2e8f0"
        sw = "1.1" if gv == 0 else "0.7"
        lines.append(f'<line x1="{ax0}" y1="{yp:.1f}" x2="{ax1}" y2="{yp:.1f}" stroke="{col}" stroke-width="{sw}"/>')
        lines.append(f'<text x="{ax0 - 4}" y="{yp + 3:.1f}" text-anchor="end" font-family="Helvetica, sans-serif" font-size="7.3" fill="#475569">{gv:+d}b</text>')

    y0_a = map_y_a(0.0)
    groups_a = [
        ("G3 Frob Sp.", "Oakley-Group-3", "direct_n5_frob_sparse_fglm"),
        ("G3 Unred Sp.", "Oakley-Group-3", "direct_n5_unred_sparse_fglm"),
        ("G4 Frob Sp.", "Oakley-Group-4", "direct_n5_frob_sparse_fglm"),
        ("G4 Unred Sp.", "Oakley-Group-4", "direct_n5_unred_sparse_fglm"),
    ]
    grp_w = aw / len(groups_a)
    bar_w = 13.0
    for idx, (lbl, gname, rname) in enumerate(groups_a):
        row = next(r for r in pricing if r["oakley_group"] == gname and r["route"] == rname)
        cx = ax0 + (idx + 0.5) * grp_w
        vals = [
            (row["margin_vs_ghs_m0"], "#2563eb"),
            (row["margin_vs_ghs_m1"], "#dc2626"),
            (row["margin_vs_ghs_m2_p0"], "#d97706"),
            (row["margin_vs_rho_m0"], "#059669"),
        ]
        for j, (val, col) in enumerate(vals):
            xb = cx + (j - 2.0) * (bar_w + 1.0)
            yv = map_y_a(val)
            top = min(y0_a, yv)
            h = max(1.5, abs(yv - y0_a))
            lines.append(f'<rect x="{xb:.1f}" y="{top:.1f}" width="{bar_w:.1f}" height="{h:.1f}" fill="{col}"/>')
        lines.append(f'<text x="{cx:.1f}" y="{ay1 + 11}" text-anchor="middle" font-family="Helvetica, sans-serif" font-size="7.1" fill="#1e293b">{html.escape(lbl)}</text>')
    lines.append(f'<text x="{(ax0 + ax1) / 2:.1f}" y="{ay1 + 23}" text-anchor="middle" font-family="Helvetica, sans-serif" font-size="7.3" fill="#334155">Direct n=5 Variants (Frob D=2^16 vs Unred D=2^20)</text>')

    leg_a = [
        ("#2563eb", "M0 vs GHS (-3.3b best)"),
        ("#dc2626", "M1 Mesh vs GHS (-21.5b)"),
        ("#d97706", "M2 TxM vs GHS (-3.8b)"),
        ("#059669", "M0 vs Rho (+7.6b G4)"),
    ]
    for idx, (col, txt) in enumerate(leg_a):
        lx = ax0 + (idx % 2) * 160
        ly = 289 + (idx // 2) * 14
        lines.append(f'<rect x="{lx}" y="{ly - 6}" width="8" height="6" fill="{col}"/>')
        lines.append(f'<text x="{lx + 11}" y="{ly}" font-family="Helvetica, sans-serif" font-size="7.0" fill="#1e293b">{html.escape(txt)}</text>')

    # Panel B: Per-Trial Cost log2(ops) vs p: SAT 2^(4p) & Measured Bridge vs K_5 (Frob/Unred) & Crossover p*
    bx0, bx1 = 422, 726
    bw = bx1 - bx0

    def map_x_b(p_val: float) -> float:
        return bx0 + bw * ((p_val - 1.0) / 38.0)

    def map_y_b(bits: float) -> float:
        v = max(0.0, min(160.0, bits))
        return ay0 + ah * (1.0 - v / 160.0)

    lines.append(
        f'<text x="{(bx0 + bx1) / 2:.1f}" y="34" text-anchor="middle" font-family="Helvetica, sans-serif" font-size="8.6" font-weight="bold" fill="#1e293b">B. Per-Trial log2(Cost) vs p &amp; SAT/Groebner Crossover p*</text>'
    )
    for gv in [0, 32, 64, 96, 128, 160]:
        yp = map_y_b(gv)
        lines.append(f'<line x1="{bx0}" y1="{yp:.1f}" x2="{bx1}" y2="{yp:.1f}" stroke="#e2e8f0" stroke-width="0.7"/>')
        lines.append(f'<text x="{bx0 - 4}" y="{yp + 3:.1f}" text-anchor="end" font-family="Helvetica, sans-serif" font-size="7.3" fill="#475569">{gv}b</text>')
    for xgv in [2, 5, 11, 20, 31, 37]:
        xp = map_x_b(xgv)
        lines.append(f'<line x1="{xp:.1f}" y1="{ay0}" x2="{xp:.1f}" y2="{ay1}" stroke="#f1f5f9" stroke-width="0.7"/>')
        lines.append(f'<text x="{xp:.1f}" y="{ay1 + 11}" text-anchor="middle" font-family="Helvetica, sans-serif" font-size="7.1" fill="#475569">{xgv}</text>')
    lines.append(f'<text x="{(bx0 + bx1) / 2:.1f}" y="{ay1 + 23}" text-anchor="middle" font-family="Helvetica, sans-serif" font-size="7.3" fill="#334155">Subfield Degree p (Toy p=2..5; Oakley G3 p=31, G4 p=37)</text>')

    # Horizontal K_5 lines
    k5_unred = MEAS["panel2_k5_unred_sparse_rho_log2"]
    k5_frob = MEAS["panel2_k5_frob_sparse_rho_log2"]
    k5_be = MEAS["panel4_breakevens"][0]["k5_breakeven_vs_ghs_m0_log2"]
    for yval, col, dash, tag in [
        (k5_unred, "#7f1d1d", "3,2", f"Unred K5={k5_unred:.1f}b"),
        (k5_frob, "#059669", "", f"Frob K5={k5_frob:.1f}b"),
        (k5_be, "#2563eb", "4,2", f"GHS BE={k5_be:.1f}b"),
    ]:
        yp = map_y_b(yval)
        d_attr = f' stroke-dasharray="{dash}"' if dash else ""
        lines.append(f'<line x1="{bx0}" y1="{yp:.1f}" x2="{bx1}" y2="{yp:.1f}" stroke="{col}" stroke-width="1.3"{d_attr}/>')
        lines.append(f'<text x="{bx1 - 2}" y="{yp - 2.5:.1f}" text-anchor="end" font-family="Helvetica, sans-serif" font-size="6.7" fill="{col}">{html.escape(tag)}</text>')

    # SAT 4p affine-core lower bound line (p=2..37)
    sat_pts = [(p_v, 4.0 * p_v) for p_v in [2, 5, 10.5, 13.5, 20, 31, 37]]
    pstr = " ".join(f"{map_x_b(x):.1f},{map_y_b(y):.1f}" for x, y in sat_pts)
    lines.append(f'<polyline fill="none" stroke="#dc2626" stroke-width="1.5" points="{pstr}"/>')

    # Live measured CaDiCaL n=3 uncensored bridge & n=5 p=2 points
    cad_n3 = [
        (r["p"], max(1.0, r["mean_unsat_conflicts"]))
        for r in sat_sum
        if r["solver"] == "cadical" and r["n_summands"] == 3 and r["subspace_kind"] == "subfield_f2p" and r["unsat_refuted"] == r["unsat_total"]
    ]
    import math
    for pv, cv in cad_n3:
        lines.append(f'<circle cx="{map_x_b(pv):.1f}" cy="{map_y_b(math.log2(cv)):.1f}" r="2.7" fill="#d97706" stroke="#ffffff" stroke-width="0.6"/>')
    cad_n5_p2 = next(
        r for r in sat_sum if r["solver"] == "cadical" and r["n_summands"] == 5 and r["p"] == 2 and r["subspace_kind"] == "subfield_f2p"
    )
    lines.append(f'<circle cx="{map_x_b(2):.1f}" cy="{map_y_b(math.log2(cad_n5_p2["mean_unsat_conflicts"])):.1f}" r="3.0" fill="#dc2626" stroke="#ffffff" stroke-width="0.6"/>')

    # Crossover vertical marker p* = 10.5
    pstar = MEAS["panel3_crossover_p_vs_k5_frob"]
    xp_s = map_x_b(pstar)
    lines.append(f'<line x1="{xp_s:.1f}" y1="{ay0}" x2="{xp_s:.1f}" y2="{ay1}" stroke="#64748b" stroke-width="1.0" stroke-dasharray="2,2"/>')
    lines.append(f'<text x="{xp_s + 3:.1f}" y="{ay0 + 11}" font-family="Helvetica, sans-serif" font-size="6.8" fill="#475569">p*={pstar:.1f}</text>')

    leg_b = [
        ("#dc2626", "SAT 2^(4p) LB (p=31:124b,37:148b)"),
        ("#d97706", "Measured n=3 bridge (k=2.62-2.83)"),
        ("#059669", "Frob S6_red K5 (41.9b, D=2^16)"),
        ("#2563eb", "GHS break-even K5* (38.6b)"),
    ]
    for idx, (col, txt) in enumerate(leg_b):
        lx = bx0 + (idx % 2) * 155
        ly = 289 + (idx // 2) * 14
        lines.append(f'<rect x="{lx}" y="{ly - 6}" width="8" height="6" fill="{col}"/>')
        lines.append(f'<text x="{lx + 11}" y="{ly}" font-family="Helvetica, sans-serif" font-size="6.9" fill="#1e293b">{html.escape(txt)}</text>')

    lines.append("</svg>\n")
    SVG_OUT.write_text("\n".join(lines), encoding="utf-8")


def render_pdf() -> None:
    styles = getSampleStyleSheet()
    title_st = ParagraphStyle("T", parent=styles["Title"], fontName="Helvetica-Bold", fontSize=12.5, leading=15, spaceAfter=4)
    h2_st = ParagraphStyle("H2", parent=styles["Heading2"], fontName="Helvetica-Bold", fontSize=9.2, leading=11.5, spaceBefore=5, spaceAfter=2.5)
    body_st = ParagraphStyle("B", parent=styles["Normal"], fontName="Helvetica", fontSize=7.8, leading=10.2, spaceAfter=3.5)

    doc = BaseDocTemplate(str(PDF_OUT), pagesize=A4, leftMargin=13 * mm, rightMargin=13 * mm, topMargin=11 * mm, bottomMargin=11 * mm)
    frame = Frame(doc.leftMargin, doc.bottomMargin, doc.width, doc.height, id="main")
    doc.addPageTemplates([PageTemplate(id="p", frames=[frame])])

    story = []
    story.append(Paragraph("LEAD-ICB-oakley-quintic-tower: Gaudry-Diem n=5 on RFC 2409 Oakley Curves vs GHS Genus-16 [pcc:unverified]", title_st))
    story.append(Paragraph(
        f"<b>Executive Closure Verdict ({MEAS['panel4_closure_verdict']}) [pcc:unverified]:</b> "
        f"Exact Riemann-Roch derivation in characteristic 2 proves S6(E1..E6,b) has {MEAS['panel2_s6_e_terms']} terms of degree {MEAS['panel2_s6_e_max_deg_x1']} "
        f"with strictly even exponents in all five (E1..E5), giving an exact Frobenius-square bijection (u1..u4,e5)=(e1^2..e4^2,e5) that drops "
        f"quotient dimension 16x from D5=2^20 ({MEAS['panel2_d5_unreduced']:,}) to D5_red=2^16 ({MEAS['panel2_d5_frob_reduced']:,}), "
        f"worker state 256x, and FGLM work 4096x (12 bits). Native Rust F4 and msolve 0.11.0 agree 100% (5/5) on n=3, n=4, and the n=5 slice. "
        f"Even with this 12-bit reduction (K5=2^{MEAS['panel2_k5_frob_sparse_rho_log2']:.2f} sparse-FGLM, beating rho on Group 4 M0 by +{MEAS['panel4_best_direct_vs_rho_m0_margin']:.2f}b), "
        f"direct n=5 STILL LOSES to GHS genus-16 across ALL three metrics on both Oakley Group 3 &amp; Group 4 "
        f"(best M0={MEAS['panel4_best_direct_vs_ghs_m0_margin']:+.2f}b, M1={MEAS['panel4_best_direct_vs_ghs_m1_margin']:+.2f}b, "
        f"M2={MEAS['panel4_best_direct_vs_ghs_m2_margin']:+.2f}b). Live SAT/CDCL (cadical/kissat) achieves 100% witness accuracy "
        f"({MEAS['panel3_sat_planted_verified']}/{MEAS['panel3_sat_planted_solved']}, 0 false-SAT) and extrapolates above exhaustive search. "
        f"Zero transfer to prime-field E(F_p) or c2tnb (transfers_to_prime_field_fp=false).",
        body_st,
    ))

    drawing = svg2rlg(str(SVG_OUT))
    if drawing is not None:
        scale = doc.width / drawing.width
        drawing.width *= scale
        drawing.height *= scale
        drawing.scale(scale, scale)
        story.append(drawing)
        story.append(Spacer(1, 2.5 * mm))

    # Table 1: Algebraic Ladder (Native F4 vs msolve 0.11.0)
    story.append(Paragraph("1. Panel 2: Exact F_q-Independent Algebraic Ladder (Native Rust F4 vs msolve 0.11.0) [pcc:unverified]", h2_st))
    t1_data = [["System", "n", "d_solv (N/M)", "GB (N/M)", "Qdim D (N/M)", "Peak Matrix", "Native F4 Mults", "Agree"]]
    for r in MEAS["panel2_algebraic_ladder"]:
        t1_data.append([
            r["label"],
            str(r["n"]),
            f"{r['native_d_solv']} / {r['msolve_d_solv']}",
            f"{r['native_gb_size']} / {r['msolve_gb_size']}",
            f"{r['native_qdim']} / {r['msolve_qdim']}",
            f"{r['msolve_peak_rows']}x{r['msolve_peak_cols']}",
            f"{r['native_f4_fq_muls']:,}",
            str(r["exact_agreement"]),
        ])
    t1 = Table(t1_data, repeatRows=1)
    t1.setStyle(TableStyle([
        ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#1e293b")),
        ("TEXTCOLOR", (0, 0), (-1, 0), colors.white),
        ("FONTNAME", (0, 0), (-1, 0), "Helvetica-Bold"),
        ("FONTSIZE", (0, 0), (-1, -1), 6.4),
        ("GRID", (0, 0), (-1, -1), 0.3, colors.HexColor("#cbd5e1")),
        ("ROWBACKGROUNDS", (0, 1), (-1, -1), [colors.white, colors.HexColor("#f8fafc")]),
    ]))
    story.append(t1)
    story.append(Spacer(1, 2.5 * mm))

    # Table 2: Panel 4 Three-Metric Pricing
    story.append(Paragraph("2. Panel 4: Oakley Group 3 (F_{2^155}) &amp; Group 4 (F_{2^185}) Three-Metric Pricing (bits; + = wins vs GHS) [pcc:unverified]", h2_st))
    t2_data = [["Group", "Route", "log2 K5", "WS (b)", "M0 Time", "M1 Mesh", "M2 TxM-p0", "vs GHS M0/M1/M2"]]
    keep_routes = {
        "matched_rho_vow": "Matched Rho / vOW",
        "ghs_genus16_transfer": "GHS Genus-16",
        "direct_n5_frob_sparse_fglm": "Direct n=5 Frob Sparse",
        "direct_n5_frob_dense_fglm": "Direct n=5 Frob Dense",
        "direct_n5_unred_sparse_fglm": "Direct n=5 Unred Sparse",
        "direct_n5_sat_affine_4p_lb": "Direct n=5 SAT (4p LB)",
    }
    for r in MEAS["panel4_pricing_rows"]:
        if r["route"] in keep_routes:
            t2_data.append([
                r["oakley_group"].replace("Oakley-", ""),
                keep_routes[r["route"]],
                f"{r['log2_ctrial']:.2f}" if r["log2_ctrial"] > 0 else "--",
                f"{r['worker_state_bits']:.1f}",
                f"{r['m0_time_bits']:.2f}",
                f"{r['m1_mesh_at_bits']:.2f}",
                f"{r['m2_txm_p0_bits']:.2f}",
                f"{r['margin_vs_ghs_m0']:+.2f} / {r['margin_vs_ghs_m1']:+.2f} / {r['margin_vs_ghs_m2_p0']:+.2f}",
            ])
    t2 = Table(t2_data, repeatRows=1)
    t2.setStyle(TableStyle([
        ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#0f172a")),
        ("TEXTCOLOR", (0, 0), (-1, 0), colors.white),
        ("FONTNAME", (0, 0), (-1, 0), "Helvetica-Bold"),
        ("FONTSIZE", (0, 0), (-1, -1), 6.2),
        ("GRID", (0, 0), (-1, -1), 0.3, colors.HexColor("#cbd5e1")),
        ("ROWBACKGROUNDS", (0, 1), (-1, -1), [colors.white, colors.HexColor("#f8fafc")]),
    ]))
    story.append(t2)
    story.append(Spacer(1, 2.0 * mm))
    story.append(Paragraph(
        f"<b>Stage-0, SAT Arm &amp; Lean 4 Verification [pcc:unverified]:</b> "
        f"EXP-OAKLEY-2c0552 Stage-0 F_17 control: {MEAS['panel2_stage0_f17_disagreements']}/{MEAS['panel2_stage0_f17_quadruples']:,} disagreements (planted_ok=true); "
        f"char-2 n=5 identity: {MEAS['panel2_char2_n5_identity_checked']}/{MEAS['panel2_char2_n5_identity_checked']} exact. "
        f"Boolean head-to-head (msolve, p=2): unchained S6 &amp; frob S6_red (10 vars, 2311x846, 476-849ms) outperform chained S3 (40 vars, 1000ms cap). "
        f"Live SAT n=3 bridge uncensored slopes: cadical k={MEAS['panel3_cadical_n3_bridge_slope_k']:.2f}, kissat k={MEAS['panel3_kissat_n3_bridge_slope_k']:.2f}; "
        f"SAT/Groebner crossover p*={MEAS['panel3_crossover_p_vs_k5_frob']:.2f} (Frob) / {MEAS['panel3_crossover_p_vs_k5_unred']:.2f} (Unred). "
        f"Lean 4 (v4.34.1): 38 zero-sorry theorems in lean/BinOakleyQuinticN5.lean (standard axioms only). Wall time: {MEAS['elapsed_s']:.2f}s.",
        body_st,
    ))

    doc.build(story)


if __name__ == "__main__":
    render_svg()
    render_pdf()
    print(f"Wrote {SVG_OUT} ({SVG_OUT.stat().st_size} B) and {PDF_OUT} ({PDF_OUT.stat().st_size} B)")
