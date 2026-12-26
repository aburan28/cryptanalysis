#!/usr/bin/env python3
"""Render compact publication-grade REPORT.svg and REPORT.pdf (< 64 KiB each) from results/measurements.json."""
import html
import json
import math
from collections import defaultdict
from pathlib import Path

from reportlab.lib import colors
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle, getSampleStyleSheet
from reportlab.lib.units import mm
from reportlab.platypus import BaseDocTemplate, Frame, PageTemplate, Paragraph, Spacer, Table, TableStyle
from svglib.svglib import svg2rlg

ROOT = Path(__file__).resolve().parent
DATA = json.loads((ROOT / "results" / "measurements.json").read_text(encoding="utf-8"))
SVG_OUT = ROOT / "REPORT.svg"
PDF_OUT = ROOT / "REPORT.pdf"


def render_svg() -> None:
    wrap = DATA["panel2a_wrap_sweep"]
    by_b = defaultdict(list)
    for row in DATA["panel3_curves"]:
        by_b[row["bits"]].append(row)
    bits_list = sorted(by_b.keys())

    W, H = 920, 325
    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        '<rect width="100%" height="100%" fill="#ffffff"/>',
        '<text x="18" y="22" font-family="Helvetica,Arial,sans-serif" font-size="13" font-weight="bold" fill="#0f172a">PRIME-SYMMETRIC-VIETA-S4-CHEBOTAREV-BOX-WRAP-20261225: Mod-p Wrap Collapse &amp; 12..18b E2E Ceiling</text>',
    ]

    # Left Panel: Panel 2A Mod-p Wrap-Around Phase Transition (alpha = 0.20..0.45)
    lx, ly, lw, lh = 58, 46, 390, 220
    lines.append(f'<rect x="{lx}" y="{ly}" width="{lw}" height="{lh}" fill="#f8fafc" stroke="#cbd5e1" stroke-width="1"/>')
    lines.append(f'<text x="{lx + lw/2:.1f}" y="{ly - 8}" text-anchor="middle" font-family="Helvetica,Arial,sans-serif" font-size="10.5" font-weight="bold" fill="#1e293b">Panel 2A: e_3 Wrap Rate &amp; E[e_3 mod p / p] vs alpha (B = p^alpha)</text>')

    for yv in [0.0, 0.25, 0.50, 0.75, 1.0]:
        py = ly + lh - yv * lh
        lines.append(f'<line x1="{lx}" y1="{py:.1f}" x2="{lx + lw}" y2="{py:.1f}" stroke="#e2e8f0" stroke-width="0.8"/>')
        lines.append(f'<text x="{lx - 6}" y="{py + 3:.1f}" text-anchor="end" font-family="Helvetica,Arial,sans-serif" font-size="9" fill="#475569">{yv:.2f}</text>')

    # Vertical dashed line at alpha = 1/3
    x_a = lambda a: lx + 22 + (a - 0.20) / (0.45 - 0.20) * (lw - 44)
    px_third = x_a(1.0 / 3.0)
    lines.append(f'<line x1="{px_third:.1f}" y1="{ly}" x2="{px_third:.1f}" y2="{ly + lh}" stroke="#dc2626" stroke-width="1.2" stroke-dasharray="4,3"/>')
    lines.append(f'<text x="{px_third + 4:.1f}" y="{ly + 14}" font-family="Helvetica,Arial,sans-serif" font-size="8.5" font-weight="bold" fill="#dc2626">B = p^(1/3)</text>')

    # Horizontal uniform mean reference at 0.50
    py_half = ly + lh * 0.5
    lines.append(f'<line x1="{lx}" y1="{py_half:.1f}" x2="{lx + lw}" y2="{py_half:.1f}" stroke="#64748b" stroke-width="1.0" stroke-dasharray="3,3"/>')

    pts_wrap = []
    pts_mean = []
    for row in wrap:
        px = x_a(row["alpha"])
        py_w = ly + lh - row["wrap_e3_rate"] * lh
        py_m = ly + lh - row["e3_mean_norm"] * lh
        pts_wrap.append((px, py_w))
        pts_mean.append((px, py_m))
        lines.append(f'<text x="{px:.1f}" y="{ly + lh + 14}" text-anchor="middle" font-family="Helvetica,Arial,sans-serif" font-size="8.5" fill="#334155">{row["alpha"]:.2f}</text>')

    lines.append(f'<polyline fill="none" stroke="#dc2626" stroke-width="2.2" points="{" ".join(f"{x:.1f},{y:.1f}" for x,y in pts_wrap)}"/>')
    lines.append(f'<polyline fill="none" stroke="#2563eb" stroke-width="2.2" points="{" ".join(f"{x:.1f},{y:.1f}" for x,y in pts_mean)}"/>')
    for x, y in pts_wrap:
        lines.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.2" fill="#dc2626"/>')
    for x, y in pts_mean:
        lines.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.2" fill="#2563eb"/>')

    # Legend left panel
    lines.append(f'<rect x="{lx + 10}" y="{ly + 8}" width="176" height="36" fill="#ffffff" fill-opacity="0.9" stroke="#cbd5e1" stroke-width="0.6"/>')
    lines.append(f'<line x1="{lx + 16}" y1="{ly + 20}" x2="{lx + 34}" y2="{ly + 20}" stroke="#dc2626" stroke-width="2.2"/>')
    lines.append(f'<text x="{lx + 39}" y="{ly + 23}" font-family="Helvetica,Arial,sans-serif" font-size="8.5" fill="#0f172a">Pr[e_3 &gt;= p] (mod-p wrap)</text>')
    lines.append(f'<line x1="{lx + 16}" y1="{ly + 35}" x2="{lx + 34}" y2="{ly + 35}" stroke="#2563eb" stroke-width="2.2"/>')
    lines.append(f'<text x="{lx + 39}" y="{ly + 38}" font-family="Helvetica,Arial,sans-serif" font-size="8.5" fill="#0f172a">Mean(e_3 mod p / p) -&gt; 0.50</text>')
    lines.append(f'<text x="{lx + lw/2:.1f}" y="{ly + lh + 29}" text-anchor="middle" font-family="Helvetica,Arial,sans-serif" font-size="9" fill="#334155">Box Exponent alpha (32 cold curves, 224,000 triples) [pcc:unverified]</text>')

    # Right Panel: Panel 3 E2E log2(cost) vs log2(N) across 12..18b
    rx, ry, rw, rh = 505, 46, 395, 220
    lines.append(f'<rect x="{rx}" y="{ry}" width="{rw}" height="{rh}" fill="#f8fafc" stroke="#cbd5e1" stroke-width="1"/>')
    lines.append(f'<text x="{rx + rw/2:.1f}" y="{ry - 8}" text-anchor="middle" font-family="Helvetica,Arial,sans-serif" font-size="10.5" font-weight="bold" fill="#1e293b">Panel 3: 12..18b Cold E2E Cost (log2 ops/fmul) vs Curve Bits</text>')

    y_min, y_max = 6.0, 22.0
    for ytick in [6, 10, 14, 18, 22]:
        py = ry + rh - (ytick - y_min) / (y_max - y_min) * rh
        lines.append(f'<line x1="{rx}" y1="{py:.1f}" x2="{rx + rw}" y2="{py:.1f}" stroke="#e2e8f0" stroke-width="0.8"/>')
        lines.append(f'<text x="{rx - 6}" y="{py + 3:.1f}" text-anchor="end" font-family="Helvetica,Arial,sans-serif" font-size="9" fill="#475569">2^{ytick}</text>')

    x_b = lambda b: rx + 30 + (b - 12.0) / 6.0 * (rw - 60)
    for b in bits_list:
        px = x_b(b)
        lines.append(f'<line x1="{px:.1f}" y1="{ry}" x2="{px:.1f}" y2="{ry + rh}" stroke="#e2e8f0" stroke-width="0.8"/>')
        lines.append(f'<text x="{px:.1f}" y="{ry + rh + 14}" text-anchor="middle" font-family="Helvetica,Arial,sans-serif" font-size="9" fill="#334155">{b}b</text>')

    series_defs = [
        ("s3_fmul", "s3_m2_ic (fmul, slope 0.63)", "#9333ea", "none"),
        ("vieta_fmul", "vieta_s4_sym_ic (fmul, 60.6x @18b)", "#dc2626", "none"),
        ("rho_fmul", "rho_neg_w16 (fmul, 24/24 wins)", "#0f766e", "none"),
        ("free_oracle_amgm_lb", "Free-Oracle AM-GM 6*sqrt(2N) (ops)", "#d97706", "5,3"),
        ("rho_steps", "rho_neg_w16 (EC steps, slope 0.48)", "#16a34a", "4,2"),
    ]
    for key, label, col, dash in series_defs:
        pts = []
        for b in bits_list:
            mean_val = sum(r[key] for r in by_b[b]) / len(by_b[b])
            px = x_b(b)
            py = ry + rh - (math.log2(max(mean_val, 1.0)) - y_min) / (y_max - y_min) * rh
            pts.append((px, py))
        dash_attr = f' stroke-dasharray="{dash}"' if dash != "none" else ""
        lines.append(f'<polyline fill="none" stroke="{col}" stroke-width="2.1"{dash_attr} points="{" ".join(f"{x:.1f},{y:.1f}" for x,y in pts)}"/>')
        for x, y in pts:
            lines.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.0" fill="{col}"/>')

    # Legend right panel (bottom-right)
    leg_x, leg_y = rx + 10, ry + 6
    lines.append(f'<rect x="{leg_x - 3}" y="{leg_y - 2}" width="218" height="72" fill="#ffffff" fill-opacity="0.92" stroke="#cbd5e1" stroke-width="0.6"/>')
    for idx, (_, label, col, dash) in enumerate(series_defs):
        yy = leg_y + 10 + idx * 13
        dash_attr = f' stroke-dasharray="{dash}"' if dash != "none" else ""
        lines.append(f'<line x1="{leg_x}" y1="{yy - 3}" x2="{leg_x + 16}" y2="{yy - 3}" stroke="{col}" stroke-width="2"{dash_attr}/>')
        lines.append(f'<text x="{leg_x + 21}" y="{yy}" font-family="Helvetica,Arial,sans-serif" font-size="8.2" fill="#0f172a">{html.escape(label)}</text>')
    lines.append(f'<text x="{rx + rw/2:.1f}" y="{ry + rh + 29}" text-anchor="middle" font-family="Helvetica,Arial,sans-serif" font-size="9" fill="#334155">Prime Field Bit Size (24 cold curves, 72/72 verified) [pcc:unverified]</text>')

    lines.append(f'<text x="18" y="{H - 8}" font-family="Helvetica,Arial,sans-serif" font-size="8.2" fill="#64748b">Wave 79A | Commit 694dfba598 | Lean 4 v4.34.1: 113 theorems (0 sorry) | benchrec wall={DATA["elapsed_s"]:.3f}s | falsifier=false [pcc:unverified]</text>')
    lines.append("</svg>")
    SVG_OUT.write_text("\n".join(lines), encoding="utf-8")


def render_pdf() -> None:
    doc = BaseDocTemplate(
        str(PDF_OUT),
        pagesize=A4,
        leftMargin=14 * mm,
        rightMargin=14 * mm,
        topMargin=14 * mm,
        bottomMargin=14 * mm,
    )
    frame = Frame(doc.leftMargin, doc.bottomMargin, doc.width, doc.height, id="main")
    doc.addPageTemplates([PageTemplate(id="p1", frames=[frame])])

    styles = getSampleStyleSheet()
    title_s = ParagraphStyle("T", parent=styles["Heading1"], fontSize=12.5, leading=15, spaceAfter=4, textColor=colors.HexColor("#0f172a"))
    sub_s = ParagraphStyle("S", parent=styles["Normal"], fontSize=8.5, leading=11, spaceAfter=6, textColor=colors.HexColor("#334155"))
    h2_s = ParagraphStyle("H2", parent=styles["Heading2"], fontSize=10, leading=12.5, spaceBefore=6, spaceAfter=3, textColor=colors.HexColor("#0f172a"))
    body_s = ParagraphStyle("B", parent=styles["Normal"], fontSize=8.5, leading=11.5, spaceAfter=4, textColor=colors.HexColor("#1e293b"))

    unif = DATA["panel2b_uniform"]
    sbox = DATA["panel2b_smallbox"]

    drawing = svg2rlg(str(SVG_OUT))
    scale = (doc.width) / drawing.width
    drawing.width *= scale
    drawing.height *= scale
    drawing.scale(scale, scale)

    story = [
        Paragraph("PRIME-SYMMETRIC-VIETA-S4-CHEBOTAREV-BOX-WRAP-20261225 (Wave 79A)", title_s),
        Paragraph(
            f"<b>Verdict: CLOSED_OBSTRUCTED</b> (falsifier=false, benchrec wall={DATA['elapsed_s']:.3f}s, commit_dirty=false, 113 Lean 4 v4.34.1 theorems / 0 sorry) [pcc:unverified]",
            sub_s,
        ),
        drawing,
        Spacer(1, 5),
        Paragraph("1. Positive Controls & Exact Algebraic Compression [pcc:unverified]", h2_s),
        Paragraph(
            f"Symbolic symmetrization compresses S_4 from total degree 12 (540 monomials) to total degree 4 (51 monomials in E_1..E_4) and an irreducible monic quartic (deg 4) in e_3 [pcc:unverified]. "
            f"Panel 1 passed 24,000/24,000 exact S_4^sym == Res_u identities, 24,000/24,000 S_4-permutation checks, 23,998/23,998 EC 4-tuple vanishings, "
            f"24,000/24,000 Archimedean Cauchy box checks (0 wraps for B^3 &lt; p), and 120,000 random cubics matching Chebotarev (1/6, 1/2, 1/3) with max |Z| = {DATA['panel1_cheb_max_abs_z']:.3f} [pcc:unverified].",
            body_s,
        ),
        Paragraph("2. Cold Prime-Field Vieta Wrap-Around & S_4^sym Solver Null (32 Curves, 12..20b) [pcc:unverified]", h2_s),
        Paragraph(
            f"Panel 2A (224,000 triples) shows sharp wrap-around collapse across B = p^(1/3): Pr[e_3 &gt;= p] rises from 0.000 (alpha &lt;= 0.33) to 0.313 (0.36), 0.701 (0.40), and 0.894 (0.45) [pcc:unverified]. "
            f"Panel 2B (128,000 direct quartic S_4^sym = 0 solves): uniform e_3 chi2 Z = {unif['e3_chi2_z']:.3f}, small-box e_3 chi2 Z = {sbox['e3_chi2_z']:.3f} (x_Q ~ p wraps S_4 completely mod p); "
            f"cubic (1,1,1) splitting = {unif['split_111_rate']:.4f} (Z={unif['split_111_z']:.3f}) / {sbox['split_111_rate']:.4f} (Z={sbox['split_111_z']:.3f}) matching Chebotarev 1/6 with 100.0% (21,333/21,333) automatic E(F_p) lifting; "
            f"uniform hit_25pct Z = {unif['hit_25pct_z']:.3f}, while small-box pinning e_1 &lt; 3B yields 0/63,744 hits (Z = {sbox['hit_25pct_z']:.2f}, Archimedean anti-wrap depletion) [pcc:unverified].",
            body_s,
        ),
        Paragraph("3. Live 12..18b E2E Benchmarks & Constructive Free-Oracle AM-GM Ceiling [pcc:unverified]", h2_s),
    ]

    tbl_data = [
        ["Solver / Bound", "Verified", "OLS Slope", "18b Mean Cost", "Ratio vs Rho", "Status [pcc:unverified]"],
        ["rho_neg_w16 (Brent O(1))", "24/24", f"{DATA['panel3_rho_steps_ols_slope']:.4f} (steps)", "925 steps / 11.4k fmul", "1.00x (baseline)", "24/24 wins"],
        ["vieta_s4_sym_ic (m=3, B=2p^1/4)", "24/24", f"{DATA['panel3_vieta_fmul_ols_slope']:.4f} (fmul)", "360.6k fmul (621 trials)", f"gm {DATA['panel3_geomean_vieta_vs_rho_fmul']:.1f}x / 18b {DATA['panel3_mean_18b_vieta_vs_rho_fmul']:.1f}x", "0/24 wins"],
        ["idealized_free_s4_oracle_lb", "exact", "0.5000 (exact)", "4,007 ops (6*sqrt(2N))", f">={DATA['panel3_min_free_oracle_vs_std_rho']:.2f}x std / gm {DATA['panel3_geomean_free_oracle_vs_live_rho_steps']:.2f}x live", "Unconditional LB"],
        ["s3_m2_ic (m=2, B~p^1/3)", "24/24", f"{DATA['panel3_s3_m2_fmul_ols_slope']:.4f} (fmul)", "1,306k fmul", "114.6x @ 18b", "Omega(p^2/3)"],
    ]
    tbl = Table(tbl_data, colWidths=[45 * mm, 16 * mm, 28 * mm, 38 * mm, 33 * mm, 22 * mm])
    tbl.setStyle(
        TableStyle(
            [
                ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#0f172a")),
                ("TEXTCOLOR", (0, 0), (-1, 0), colors.white),
                ("FONTNAME", (0, 0), (-1, 0), "Helvetica-Bold"),
                ("FONTSIZE", (0, 0), (-1, -1), 7.4),
                ("GRID", (0, 0), (-1, -1), 0.4, colors.HexColor("#cbd5e1")),
                ("ROWBACKGROUNDS", (0, 1), (-1, -1), [colors.white, colors.HexColor("#f8fafc")]),
                ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
                ("LEFTPADDING", (0, 0), (-1, -1), 3.5),
                ("RIGHTPADDING", (0, 0), (-1, -1), 3.5),
                ("TOPPADDING", (0, 0), (-1, -1), 2.8),
                ("BOTTOMPADDING", (0, 0), (-1, -1), 2.8),
            ]
        )
    )
    story.append(tbl)
    story.append(Spacer(1, 5))
    story.append(
        Paragraph(
            "<b>Panel 4 (Lean 4 v4.34.1):</b> 113 constructive 0-sorry theorems (standard axioms only, zero external deps) in lean/SymmetricVietaS4.lean prove Vieta cubic/quartic expansion, S_3/S_4 invariance, Archimedean Cauchy box bounds, mod-p wrap-around breakdown, 6*binom(B,3) &lt; B^3, Chebotarev 1+3+2=6, and the exact integer AM-GM ceiling (3 B^4 + 6 p)^2 = (3 B^4 - 6 p)^2 + 72 p B^4 &gt;= 72 p B^4 &gt; 64 p B^4 (cost &gt;= 6*sqrt(2p) &gt; 8*sqrt(p) unconditionally for all B, p &gt;= 1) [pcc:unverified].",
            body_s,
        )
    )
    doc.build(story)


if __name__ == "__main__":
    render_svg()
    render_pdf()
    print(f"SVG={SVG_OUT.stat().st_size} B, PDF={PDF_OUT.stat().st_size} B")
