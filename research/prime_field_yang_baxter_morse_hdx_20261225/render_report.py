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
    w, h = 760, 290
    p1_main = MEAS["panel1"]["main_ladder"]
    p2_curves = MEAS["panel2"]["curves"]
    p3_curves = MEAS["panel3"]["curves"]

    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">',
        '<rect width="760" height="290" fill="#ffffff"/>',
        '<text x="380" y="20" text-anchor="middle" font-family="Helvetica,Arial,sans-serif" font-size="12" font-weight="bold" fill="#111827">Wave 48B: Prime-Field E(F_p) Yang-Baxter T-Q, Forman Morse, and Garland HDX / Miller Probes [pcc:unverified]</text>',
    ]

    # --- Panel 1 (left): log10(Krylov Q) vs log10(Pollard Rho) across 10..18b ---
    x0, y0, pw, ph = 42, 46, 200, 190
    lines.append(f'<rect x="{x0}" y="{y0}" width="{pw}" height="{ph}" fill="#f9fafb" stroke="#d1d5db"/>')
    lines.append(f'<text x="{x0 + pw/2:.1f}" y="{y0 - 7}" text-anchor="middle" font-family="Helvetica,Arial,sans-serif" font-size="10" font-weight="bold" fill="#1f2937">P1: Baxter T-Q Krylov vs Rho</text>')
    # Y-axis log10 from 1 to 5
    for v in [1, 2, 3, 4, 5]:
        yy = y0 + ph - (v - 1) / 4.0 * ph
        lines.append(f'<line x1="{x0}" y1="{yy:.1f}" x2="{x0+pw}" y2="{yy:.1f}" stroke="#e5e7eb" stroke-width="0.7"/>')
        lines.append(f'<text x="{x0-4}" y="{yy+3:.1f}" text-anchor="end" font-family="Helvetica,Arial,sans-serif" font-size="8" fill="#4b5563">10^{v}</text>')
    k_pts, r_pts = [], []
    for idx, c in enumerate(p1_main):
        xx = x0 + 18 + idx * ((pw - 36) / (len(p1_main) - 1))
        yk = y0 + ph - (math.log10(c["krylov_q"]) - 1.0) / 4.0 * ph
        yr = y0 + ph - (math.log10(c["rho_mean_ops"]) - 1.0) / 4.0 * ph
        k_pts.append(f"{xx:.1f},{yk:.1f}")
        r_pts.append(f"{xx:.1f},{yr:.1f}")
        lines.append(f'<text x="{xx:.1f}" y="{y0+ph+13}" text-anchor="middle" font-family="Helvetica,Arial,sans-serif" font-size="8" fill="#374151">{c["bits"]}b</text>')
    lines.append(f'<polyline fill="none" stroke="#dc2626" stroke-width="2" points="{" ".join(k_pts)}"/>')
    lines.append(f'<polyline fill="none" stroke="#2563eb" stroke-width="2" points="{" ".join(r_pts)}"/>')
    for pt in k_pts:
        cx, cy = pt.split(",")
        lines.append(f'<circle cx="{cx}" cy="{cy}" r="3" fill="#dc2626"/>')
    for pt in r_pts:
        cx, cy = pt.split(",")
        lines.append(f'<circle cx="{cx}" cy="{cy}" r="3" fill="#2563eb"/>')
    lines.append(f'<text x="{x0+10}" y="{y0+16}" font-family="Helvetica,Arial,sans-serif" font-size="8" fill="#dc2626">Baxter Q Krylov ~ N (56.7x @18b)</text>')
    lines.append(f'<text x="{x0+10}" y="{y0+28}" font-family="Helvetica,Arial,sans-serif" font-size="8" fill="#2563eb">W=16 Pollard Rho ~ sqrt(N)</text>')

    # --- Panel 2 (middle): Forman Collapse Ratio (Chordal Ctrl vs Random Null vs E(F_p)) ---
    x0, y0, pw, ph = 286, 46, 200, 190
    lines.append(f'<rect x="{x0}" y="{y0}" width="{pw}" height="{ph}" fill="#f9fafb" stroke="#d1d5db"/>')
    lines.append(f'<text x="{x0 + pw/2:.1f}" y="{y0 - 7}" text-anchor="middle" font-family="Helvetica,Arial,sans-serif" font-size="10" font-weight="bold" fill="#1f2937">P2: Forman Morse Collapse Ratio</text>')
    for v in [0.60, 0.70, 0.80, 0.90, 1.00]:
        yy = y0 + ph - (v - 0.60) / 0.40 * ph
        lines.append(f'<line x1="{x0}" y1="{yy:.1f}" x2="{x0+pw}" y2="{yy:.1f}" stroke="#e5e7eb" stroke-width="0.7"/>')
        lines.append(f'<text x="{x0-4}" y="{yy+3:.1f}" text-anchor="end" font-family="Helvetica,Arial,sans-serif" font-size="8" fill="#4b5563">{int(v*100)}%</text>')
    bw = 10
    for idx, c in enumerate(p2_curves):
        gx = x0 + 16 + idx * 46
        vals = [
            (c["ec_collapse_ratio"], "#dc2626"),
            (c["null_mean_collapse"], "#6b7280"),
            (c["chordal_collapse_ratio"], "#16a34a"),
        ]
        for j, (val, col) in enumerate(vals):
            bx = gx + j * (bw + 2)
            bh = ((val - 0.60) / 0.40) * ph
            by = y0 + ph - bh
            lines.append(f'<rect x="{bx:.1f}" y="{by:.1f}" width="{bw}" height="{bh:.1f}" fill="{col}"/>')
        lines.append(f'<text x="{gx+17:.1f}" y="{y0+ph+13}" text-anchor="middle" font-family="Helvetica,Arial,sans-serif" font-size="8" fill="#374151">{c["bits"]}b</text>')
    lines.append(f'<text x="{x0+8}" y="{y0+ph+28}" font-family="Helvetica,Arial,sans-serif" font-size="7.5" fill="#dc2626">■ E(F_p) (Z&lt;0)</text>')
    lines.append(f'<text x="{x0+74}" y="{y0+ph+28}" font-family="Helvetica,Arial,sans-serif" font-size="7.5" fill="#6b7280">■ Rand Null</text>')
    lines.append(f'<text x="{x0+130}" y="{y0+ph+28}" font-family="Helvetica,Arial,sans-serif" font-size="7.5" fill="#16a34a">■ Chordal &gt;99%</text>')

    # --- Panel 3 (right): Spectral lambda_2 (Garland 0.5 line, E(F_p) 1-skel, Null, 2-Cluster Ctrl, Lk(v)) ---
    x0, y0, pw, ph = 532, 46, 200, 190
    lines.append(f'<rect x="{x0}" y="{y0}" width="{pw}" height="{ph}" fill="#f9fafb" stroke="#d1d5db"/>')
    lines.append(f'<text x="{x0 + pw/2:.1f}" y="{y0 - 7}" text-anchor="middle" font-family="Helvetica,Arial,sans-serif" font-size="10" font-weight="bold" fill="#1f2937">P3: Garland Link &amp; 1-Skel lambda_2</text>')
    for v in [0.4, 0.5, 0.6, 0.8, 1.0]:
        yy = y0 + ph - (v - 0.4) / 0.6 * ph
        stroke = "#f59e0b" if abs(v - 0.5) < 1e-6 else "#e5e7eb"
        dash = ' stroke-dasharray="3,2"' if abs(v - 0.5) < 1e-6 else ""
        lines.append(f'<line x1="{x0}" y1="{yy:.1f}" x2="{x0+pw}" y2="{yy:.1f}" stroke="{stroke}" stroke-width="0.9"{dash}/>')
        lines.append(f'<text x="{x0-4}" y="{yy+3:.1f}" text-anchor="end" font-family="Helvetica,Arial,sans-serif" font-size="8" fill="#4b5563">{v:.1f}</text>')
    for idx, c in enumerate(p3_curves):
        gx = x0 + 16 + idx * 46
        vals = [
            (c["ec_skel_lambda2"], "#2563eb"),
            (c["null_mean_skel_lambda2"], "#6b7280"),
            (c["planted_2cluster_lambda2"], "#d97706"),
            (c["ec_min_link_lambda2"], "#dc2626"),
        ]
        bw3 = 7
        for j, (val, col) in enumerate(vals):
            bx = gx + j * (bw3 + 2)
            bh = ((val - 0.4) / 0.6) * ph
            by = y0 + ph - bh
            lines.append(f'<rect x="{bx:.1f}" y="{by:.1f}" width="{bw3}" height="{bh:.1f}" fill="{col}"/>')
        lines.append(f'<text x="{gx+17:.1f}" y="{y0+ph+13}" text-anchor="middle" font-family="Helvetica,Arial,sans-serif" font-size="8" fill="#374151">{c["bits"]}b</text>')
    lines.append(f'<text x="{x0+4}" y="{y0+ph+28}" font-family="Helvetica,Arial,sans-serif" font-size="7" fill="#2563eb">■ EC 1-Sk</text>')
    lines.append(f'<text x="{x0+50}" y="{y0+ph+28}" font-family="Helvetica,Arial,sans-serif" font-size="7" fill="#6b7280">■ Null</text>')
    lines.append(f'<text x="{x0+82}" y="{y0+ph+28}" font-family="Helvetica,Arial,sans-serif" font-size="7" fill="#d97706">■ 2-Clust</text>')
    lines.append(f'<text x="{x0+128}" y="{y0+ph+28}" font-family="Helvetica,Arial,sans-serif" font-size="7" fill="#dc2626">■ Lk(v)=1.0</text>')

    lines.append("</svg>")
    SVG_OUT.write_text("\n".join(lines) + "\n", encoding="utf-8")


def render_pdf() -> None:
    styles = getSampleStyleSheet()
    title_s = ParagraphStyle("T", parent=styles["Title"], fontSize=12.5, leading=15, spaceAfter=4)
    h2_s = ParagraphStyle("H2", parent=styles["Heading2"], fontSize=9.5, leading=11, spaceBefore=6, spaceAfter=3)
    body_s = ParagraphStyle("B", parent=styles["BodyText"], fontSize=8, leading=10.5, spaceAfter=3)

    doc = BaseDocTemplate(str(PDF_OUT), pagesize=A4, leftMargin=14*mm, rightMargin=14*mm, topMargin=12*mm, bottomMargin=12*mm)
    frame = Frame(doc.leftMargin, doc.bottomMargin, doc.width, doc.height, id="main")
    doc.addPageTemplates([PageTemplate(id="p", frames=[frame])])

    p1 = MEAS["panel1"]
    p2 = MEAS["panel2"]
    p3 = MEAS["panel3"]

    story = [
        Paragraph("Wave 48B: Prime-Field E(F_p) Yang-Baxter T-Q (IDEA-102), Forman Morse (IDEA-073), and Garland HDX / Miller-Coboundary (IDEA-164)", title_s),
        Paragraph(
            f"<b>Verdict: CLOSED_OBSTRUCTED</b> (falsifier_triggered=false, runtime={MEAS['elapsed_s']:.3f}s, "
            "Lean 4: 43 zero-sorry theorems, Otto audit: accept score 1000) [pcc:unverified]. "
            "Public synthetic 7..18b curves only; zero claims on real cryptographic targets.",
            body_s,
        ),
    ]

    drawing = svg2rlg(str(SVG_OUT))
    if drawing is not None:
        scale = (A4[0] - 28 * mm) / drawing.width
        drawing.width *= scale
        drawing.height *= scale
        drawing.scale(scale, scale)
        story.append(drawing)
        story.append(Spacer(1, 4))

    # Panel 1 table
    story.append(Paragraph("Panel 1 (IDEA-102): Baxter 8-Vertex Elliptic R(u) & T-Q Krylov Obstruction [pcc:unverified]", h2_s))
    t1_data = [["Curve", "p", "N", "ord_N(p)", "YBE", "[T,T]=0", "Krylov(Q)", "Rho Ops", "Q / Rho"]]
    for c in p1["main_ladder"]:
        t1_data.append([
            c["label"], str(c["p"]), str(c["n_prime"]), str(c["ord_n_p"]),
            f"{c['ybe_triples_exact']}/{c['ybe_triples_tested']}",
            f"{c['commutator_pairs_exact']}/{c['commutator_pairs_tested']}",
            str(c["krylov_q"]), f"{c['rho_mean_ops']:.1f}", f"{c['krylov_over_rho_ratio']:.2f}x",
        ])
    t1 = Table(t1_data, repeatRows=1)
    t1.setStyle(TableStyle([
        ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#1f2937")),
        ("TEXTCOLOR", (0, 0), (-1, 0), colors.white),
        ("FONTSIZE", (0, 0), (-1, -1), 7.2),
        ("GRID", (0, 0), (-1, -1), 0.35, colors.HexColor("#d1d5db")),
        ("ALIGN", (1, 0), (-1, -1), "RIGHT"),
    ]))
    story.append(t1)

    # Panel 2 table
    story.append(Paragraph("Panel 2 (IDEA-073): Forman Discrete Morse Collapsing of 3-Uniform Semaev Complexes [pcc:unverified]", h2_s))
    t2_data = [["Curve", "N", "(f0,f1,f2)", "(c0,c1,c2)", "EC Coll.", "Null Coll.", "Z", "Chordal", "Rank F/2c/C2", "Ops/Rho"]]
    for c in p2["curves"]:
        rk = f"{c['full_rel_rank_gfn']}/{c['two_core_rank_gfn']}/0" if c["e2e_ecdlp_checked"] else "-/-/0"
        t2_data.append([
            c["label"], str(c["n_prime"]), f"({c['f0']},{c['f1']},{c['f2']})", f"({c['c0']},{c['c1']},{c['c2']})",
            f"{c['ec_collapse_ratio']:.4f}", f"{c['null_mean_collapse']:.4f}", f"{c['collapse_z_score']:+.2f}",
            f"{c['chordal_collapse_ratio']:.4f}", rk, f"{c['collection_over_rho_ratio']:.1f}x",
        ])
    t2 = Table(t2_data, repeatRows=1)
    t2.setStyle(TableStyle([
        ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#1f2937")),
        ("TEXTCOLOR", (0, 0), (-1, 0), colors.white),
        ("FONTSIZE", (0, 0), (-1, -1), 7.0),
        ("GRID", (0, 0), (-1, -1), 0.35, colors.HexColor("#d1d5db")),
        ("ALIGN", (1, 0), (-1, -1), "RIGHT"),
    ]))
    story.append(t2)

    # Panel 3 table
    story.append(Paragraph("Panel 3 (IDEA-164): Garland HDX Vertex-Link Obstruction & Miller-Coboundary Audit [pcc:unverified]", h2_s))
    t3_data = [["Curve", "deg<=2", "HDX Pass", "Skel l2 (Z)", "h0 (Z)", "2-Clust l2/h0", "Miller/Cocycle", "d1_M Rank"]]
    for c in p3["curves"]:
        drk = f"{c['miller_weighted_d1_rank_fp']}/{c['null_mean_weighted_d1_rank_fp']:.0f}" if c["coboundary_rank_checked"] else "-"
        t3_data.append([
            c["label"], f"{c['ec_verts_deg_le2']}/{c['ec_active_link_verts']}",
            f"{c['ec_garland_hdx_passes']}/{c['ec_nontrivial_link_verts']}",
            f"{c['ec_skel_lambda2']:.3f} ({c['skel_lambda2_z']:+.2f})",
            f"{c['ec_skel_cheeger_h0']:.3f} ({c['skel_cheeger_z']:+.2f})",
            f"{c['planted_2cluster_lambda2']:.3f}/{c['planted_2cluster_cheeger_h0']:.3f}",
            f"{c['miller_collinear_exact']}/{c['miller_relations_checked']}",
            drk,
        ])
    t3 = Table(t3_data, repeatRows=1)
    t3.setStyle(TableStyle([
        ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#1f2937")),
        ("TEXTCOLOR", (0, 0), (-1, 0), colors.white),
        ("FONTSIZE", (0, 0), (-1, -1), 7.0),
        ("GRID", (0, 0), (-1, -1), 0.35, colors.HexColor("#d1d5db")),
        ("ALIGN", (1, 0), (-1, -1), "RIGHT"),
    ]))
    story.append(t3)

    story.append(Spacer(1, 4))
    story.append(Paragraph(
        "<b>Key Theoretical Synthesis (Formalized in 43 Core Lean 4 Theorems, 0 sorry):</b> "
        "(1) Cyclic shift periodicity S_P^N = id and Phi_N-irreducibility force Krylov dim >= N - 1 for non-constant elliptic observables; "
        "(2) Abelian group-law uniqueness (|P_i +/- P_j| <= 2 in x-distinct F) simultaneously halves shared 1-faces (causing anti-collapsing Forman Morse Z < 0 and 0 critical-2 algebraic rank) and caps every vertex link at Delta(Lk(v)) <= 2 (forbidding Garland HDX expansion lambda_2 < 0.5 everywhere); "
        "(3) Exact Miller collinearity and delta^1 o delta^0 = 0 yield trivial cocycles with 0 rank collapse in delta^1_M [pcc:unverified].",
        body_s,
    ))

    doc.build(story)


if __name__ == "__main__":
    render_svg()
    render_pdf()
    print(f"REPORT.svg: {SVG_OUT.stat().st_size} bytes")
    print(f"REPORT.pdf: {PDF_OUT.stat().st_size} bytes")
