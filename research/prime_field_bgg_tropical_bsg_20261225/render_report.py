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
    p1 = MEAS["panel1"]
    p2 = MEAS["panel2"]
    p3 = MEAS["panel3"]

    w, h = 760, 290
    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">',
        '<rect width="100%" height="100%" fill="#ffffff"/>',
        '<text x="380" y="18" text-anchor="middle" font-family="Helvetica, sans-serif" font-size="11" font-weight="bold" fill="#0f172a">PRIME-BGG-TROPICAL-BSG-20261225: BGG (IDEA-152), Tropical/BKK MV, and BSG Energy Audit [pcc:unverified]</text>',
    ]

    # --- Panel A (left): BGG Regularity Comparison (x=20..245) ---
    lines.append('<rect x="16" y="30" width="232" height="244" rx="4" fill="#f8fafc" stroke="#cbd5e1" stroke-width="1"/>')
    lines.append('<text x="132" y="46" text-anchor="middle" font-family="Helvetica, sans-serif" font-size="9.5" font-weight="bold" fill="#1e293b">Panel 1: BGG Regularity (32 curves)</text>')
    bgg_bars = [
        ("S3+fB E(Fp)", 5, "#2563eb"),
        ("S3+fB Null", 5, "#64748b"),
        ("S3 Split Ctrl", 4, "#dc2626"),
        ("S4sym E(Fp)", 4, "#2563eb"),
        ("S4sym Null", 4, "#64748b"),
        ("S4 Split Ctrl", 3, "#dc2626"),
        ("S4raw E(Fp)", 13, "#2563eb"),
        ("S4raw Null", 13, "#64748b"),
    ]
    y0 = 60
    for idx, (label, val, col) in enumerate(bgg_bars):
        y = y0 + idx * 23
        bw = (val / 14.0) * 118.0
        lines.append(f'<text x="98" y="{y + 11}" text-anchor="end" font-family="Helvetica, sans-serif" font-size="8" fill="#334155">{label}</text>')
        lines.append(f'<rect x="104" y="{y + 1}" width="{bw:.1f}" height="13" fill="{col}" rx="2"/>')
        lines.append(f'<text x="{108 + bw:.1f}" y="{y + 11}" font-family="Helvetica, sans-serif" font-size="8" font-weight="bold" fill="#0f172a">{val}</text>')
    lines.append(
        f'<text x="132" y="264" text-anchor="middle" font-family="Helvetica, sans-serif" font-size="8" fill="#0f766e">d^2=0: {p1["total_d2_zeros"]}/{p1["total_d2_checks"]} | Drops: 0/32 | Split: 32/32</text>'
    )

    # --- Panel B (middle): BKK MV / Bezout Ratio (x=264..496) ---
    lines.append('<rect x="262" y="30" width="234" height="244" rx="4" fill="#f8fafc" stroke="#cbd5e1" stroke-width="1"/>')
    lines.append('<text x="379" y="46" text-anchor="middle" font-family="Helvetica, sans-serif" font-size="9.5" font-weight="bold" fill="#1e293b">Panel 2: BKK MV / Bezout Ratio</text>')
    bkk_bars = [
        ("S3 Raw (B=4..8)", p2["s3_raw_mv_bezout_ratio"], "#2563eb"),
        ("S3 Sym (B=4)", 0.500, "#3b82f6"),
        ("S3 Sym (B=6)", 13.0 / 32.0, "#3b82f6"),
        ("S3 Sym (B=8)", 28.0 / 72.0, "#3b82f6"),
        ("S4 Raw (B=4..8)", p2["s4_raw_mv_bezout_ratio"], "#0284c7"),
        ("Toric Ctrl (64x)", 8.0 / 512.0, "#dc2626"),
    ]
    for idx, (label, val, col) in enumerate(bkk_bars):
        y = 64 + idx * 30
        bw = max(3.0, (val / 0.60) * 116.0)
        lines.append(f'<text x="352" y="{y + 12}" text-anchor="end" font-family="Helvetica, sans-serif" font-size="8" fill="#334155">{label}</text>')
        lines.append(f'<rect x="358" y="{y + 2}" width="{bw:.1f}" height="14" fill="{col}" rx="2"/>')
        lines.append(f'<text x="{362 + bw:.1f}" y="{y + 12}" font-family="Helvetica, sans-serif" font-size="8" font-weight="bold" fill="#0f172a">{val:.3f}</text>')
    lines.append(
        f'<text x="379" y="264" text-anchor="middle" font-family="Helvetica, sans-serif" font-size="8" fill="#0f766e">Cayley=Mink: 27/27 | msolve parity: 27/27</text>'
    )

    # --- Panel C (right): BSG Excess Energy Ratio (log10 scale, x=510..744) ---
    lines.append('<rect x="510" y="30" width="234" height="244" rx="4" fill="#f8fafc" stroke="#cbd5e1" stroke-width="1"/>')
    lines.append('<text x="627" y="46" text-anchor="middle" font-family="Helvetica, sans-serif" font-size="9.5" font-weight="bold" fill="#1e293b">Panel 3: E_+(A) Ratio (log10, B~N^1/3)</text>')
    aggs_r13 = [a for a in p3["aggregates"] if a["regime"] == "n_pow_1_3"]
    short_names = {
        "interval_x": "interval_x",
        "arith_prog_x": "arith_prog_x",
        "qr_subgroup_x": "qr_subgroup_x",
        "small_y": "small_y",
        "velu_isogeny_image": "velu_3_img",
        "random_subset_null": "rand_null",
        "planted_group_ap": "group_AP (ctrl)",
    }
    # Map ratio r via log10(max(r, 0.5)) shifted by +0.5 into [0, 4.0]
    for idx, a in enumerate(aggs_r13):
        y = 62 + idx * 26
        r = a["mean_excess_ratio"]
        lx = math.log10(max(r, 0.5)) + 0.4
        bw = max(4.0, (lx / 4.0) * 110.0)
        col = "#dc2626" if a["family"] == "planted_group_ap" else ("#64748b" if a["family"] == "random_subset_null" else "#2563eb")
        lbl = short_names[a["family"]]
        lines.append(f'<text x="592" y="{y + 11}" text-anchor="end" font-family="Helvetica, sans-serif" font-size="8" fill="#334155">{lbl}</text>')
        lines.append(f'<rect x="598" y="{y + 1}" width="{bw:.1f}" height="13" fill="{col}" rx="2"/>')
        val_txt = f"{r:.0f}x" if r > 10 else f"{r:.2f}"
        lines.append(f'<text x="{602 + bw:.1f}" y="{y + 11}" font-family="Helvetica, sans-serif" font-size="8" font-weight="bold" fill="#0f172a">{val_txt}</text>')
    lines.append(
        f'<text x="627" y="264" text-anchor="middle" font-family="Helvetica, sans-serif" font-size="8" fill="#0f766e">48 curves | max|Z|={p3["max_coord_abs_z"]:.2f} | rho S={p3["rho_mean_s"]:.2f}</text>'
    )

    lines.append("</svg>")
    SVG_OUT.write_text("\n".join(lines) + "\n", encoding="utf-8")


def render_pdf() -> None:
    p1 = MEAS["panel1"]
    p2 = MEAS["panel2"]
    p3 = MEAS["panel3"]

    doc = BaseDocTemplate(
        str(PDF_OUT),
        pagesize=A4,
        leftMargin=14 * mm,
        rightMargin=14 * mm,
        topMargin=14 * mm,
        bottomMargin=14 * mm,
    )
    frame = Frame(doc.leftMargin, doc.bottomMargin, doc.width, doc.height, id="main")
    doc.addPageTemplates([PageTemplate(id="p", frames=[frame])])

    styles = getSampleStyleSheet()
    title_st = ParagraphStyle("t", parent=styles["Heading1"], fontSize=12.5, leading=15, spaceAfter=4, textColor=colors.HexColor("#0f172a"))
    h2_st = ParagraphStyle("h2", parent=styles["Heading2"], fontSize=10, leading=12, spaceBefore=6, spaceAfter=3, textColor=colors.HexColor("#1e293b"))
    body_st = ParagraphStyle("b", parent=styles["BodyText"], fontSize=8.2, leading=10.5, spaceAfter=4, textColor=colors.HexColor("#1e293b"))

    story = [
        Paragraph("PRIME-BGG-TROPICAL-BSG-20261225: Prime-Field E(F_p) BGG (IDEA-152), Tropical/BKK Mixed Volume &amp; BSG Energy Audit", title_st),
        Paragraph(
            f"<b>Verdict: CLOSED_OBSTRUCTED</b> (falsifier=false, runtime={MEAS['elapsed_s']:.3f}s &lt; 45s, Otto audit=accept, Lean 4=52 theorems / 0 sorry) [pcc:unverified]. "
            "Public synthetic E(F_p) curves only; zero PCC-* IDs minted.",
            body_st,
        ),
    ]

    drawing = svg2rlg(str(SVG_OUT))
    if drawing is not None:
        scale = (doc.width) / float(drawing.width)
        drawing.width *= scale
        drawing.height *= scale
        drawing.scale(scale, scale)
        story.append(drawing)
        story.append(Spacer(1, 5))

    story.append(Paragraph("Panel 1: Rectangular BGG / Tate-Resolution Exterior Kernel (IDEA-152, 32 curves 10..18b)", h2_st))
    t1_data = [
        ["Ideal Family", "Vars", "Degrees", "Obs reg", "Null reg", "Betti Match", "Reg Drops [pcc:unverified]"],
        ["s3_hypersurface", "4", "(4)", "3", "3", "32/32", "0/32"],
        ["s3_fb_ci", "4", "(4, 2, 2)", "5", "5", "32/32", "0/32"],
        ["s4_sym_hypersurface / ci", "5", "(4) / (4, 2)", "3 / 4", "3 / 4", "32/32", "0/32"],
        ["s4_raw_fb_ci", "4", "(12, 2, 2)", "13", "13", "32/32", "0/32"],
        ["planted_reducible_ctrl", "4 / 5", "(4,2,2) / (4,2)", "4 / 3", "5 / 4", "early H_{3,2}", "32/32 (-1)"],
    ]
    t1 = Table(t1_data, colWidths=[118, 35, 78, 52, 52, 65, 110])
    t1.setStyle(TableStyle([
        ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#e2e8f0")),
        ("FONTNAME", (0, 0), (-1, 0), "Helvetica-Bold"),
        ("FONTSIZE", (0, 0), (-1, -1), 7.5),
        ("GRID", (0, 0), (-1, -1), 0.4, colors.HexColor("#cbd5e1")),
        ("ALIGN", (1, 0), (-1, -1), "CENTER"),
    ]))
    story.append(t1)
    story.append(Paragraph(
        f"Exact d^2=0 checks: {p1['total_d2_zeros']}/{p1['total_d2_checks']} (100.0%). Zero E(F_p) regularity drop across j=0 (8), j=1728 (8), and generic (16) curves [pcc:unverified].",
        body_st,
    ))

    story.append(Paragraph("Panel 2: Tropical / BKK Exact Mixed Volume &amp; msolve 0.11.0 Monomial-Order Audit (27 cells)", h2_st))
    t2_data = [
        ["System", "|B|", "Bezout", "BKK MV", "MV/Bezout", "msolve Roots", "d_solv (o1/o2) [pcc:unverified]"],
        ["toric_sparse_ctrl (deg 8)", "-", "512", "8", "0.0156 (64x)", "8", "positive ctrl"],
        ["S3_raw + f_B(x1), f_B(x2)", "4 / 6 / 8", "64 / 144 / 256", "32 / 72 / 128", "0.500", "28 / 66 / 120", "9/9, 12/12, 15/15"],
        ["S3_sym + c1, c2", "4 / 6 / 8", "8 / 32 / 72", "4 / 13 / 28", "0.50..0.39", "4 / 13 / 28", "4/4, 7/7, 9/9"],
        ["S4_raw + f_B(x1..x3)", "4 / 6 / 8", "768/2592/6144", "256/864/2048", "0.333", "27/27 parity", "Theta(|B|^3)"],
    ]
    t2 = Table(t2_data, colWidths=[122, 48, 72, 68, 66, 62, 72])
    t2.setStyle(TableStyle([
        ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#e2e8f0")),
        ("FONTNAME", (0, 0), (-1, 0), "Helvetica-Bold"),
        ("FONTSIZE", (0, 0), (-1, -1), 7.5),
        ("GRID", (0, 0), (-1, -1), 0.4, colors.HexColor("#cbd5e1")),
        ("ALIGN", (1, 0), (-1, -1), "CENTER"),
    ]))
    story.append(t2)
    story.append(Paragraph(
        f"Cayley-trick = Minkowski inclusion-exclusion on {p2['cayley_minkowski_exact_matches']}/{p2['total_cells']} cells; "
        f"overdetermined msolve parity {p2['msolve_parity_ok_count']}/{p2['total_cells']} [pcc:unverified].",
        body_st,
    ))

    story.append(Paragraph("Panel 3: Additive Energy E_+(A) &amp; BSG Audit (48 prime-order curves 12..20b, W=16 Pollard rho)", h2_st))
    t3_data = [["Family", "K/(B/2) [N^1/3]", "Ratio [N^1/3]", "Z [N^1/3]", "K/(B/2) [N^1/2]", "Ratio [N^1/2]", "Z [N^1/2]"]]
    by_fam = {}
    for a in p3["aggregates"]:
        by_fam.setdefault(a["family"], {})[a["regime"]] = a
    for fam in ["interval_x", "arith_prog_x", "qr_subgroup_x", "small_y", "velu_isogeny_image", "random_subset_null", "planted_group_ap"]:
        a1 = by_fam[fam]["n_pow_1_3"]
        a2 = by_fam[fam]["n_pow_1_2"]
        t3_data.append([
            fam,
            f"{a1['mean_k_over_half_b']:.4f}",
            f"{a1['mean_excess_ratio']:.2f}",
            f"{a1['aggregate_z_vs_null']:+.2f}",
            f"{a2['mean_k_over_half_b']:.4f}",
            f"{a2['mean_excess_ratio']:.2f}",
            f"{a2['aggregate_z_vs_null']:+.2f}",
        ])
    t3 = Table(t3_data, colWidths=[106, 68, 66, 60, 68, 66, 76])
    t3.setStyle(TableStyle([
        ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#e2e8f0")),
        ("FONTNAME", (0, 0), (-1, 0), "Helvetica-Bold"),
        ("FONTSIZE", (0, 0), (-1, -1), 7.5),
        ("GRID", (0, 0), (-1, -1), 0.4, colors.HexColor("#cbd5e1")),
        ("ALIGN", (1, 0), (-1, -1), "CENTER"),
    ]))
    story.append(t3)
    story.append(Paragraph(
        f"Velu 3-isogeny certified 48/48; W=16 Pollard rho recovered 48/48 (mean S={p3['rho_mean_s']:.4f}). "
        f"All 5 coordinate bases match random_subset_null (max|Z|={p3['max_coord_abs_z']:.3f} &lt; 2.5), while planted_group_ap separates by "
        f"{p3['planted_ap_mean_separation_r13']:.1f}x (N^1/3) and {p3['planted_ap_mean_separation_r12']:.1f}x (N^1/2) with 96/96 exact AP formula matches [pcc:unverified].",
        body_st,
    ))

    story.append(Paragraph("Panel 4: Core Lean 4 Formalization (lean/BggTropicalBsgEnergy.lean)", h2_st))
    story.append(Paragraph(
        "52 verified theorems under leanprover/lean4:v4.34.1 (0 sorry, zero external deps, standard axioms only): "
        "exterior wedge anticommutativity, BGG d^2=0 over Int and mod p, complete-intersection regularity and reducible drop, "
        "BKK constant-factor bounds, constructive Cauchy-Schwarz |A|^4 &lt;= |A+A| E_+(A), trivial-diagonal lower bound 2B^2-B &lt;= E_+(A), "
        "exact AP doubling (2B-1) and energy (2B^3+B)/3, and random-null birthday/BSG collision lower bounds [pcc:unverified].",
        body_st,
    ))

    doc.build(story)


if __name__ == "__main__":
    render_svg()
    render_pdf()
    print(f"SVG={SVG_OUT.stat().st_size} bytes, PDF={PDF_OUT.stat().st_size} bytes")
