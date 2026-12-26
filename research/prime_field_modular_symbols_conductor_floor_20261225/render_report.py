#!/usr/bin/env python3
"""Render publication-grade REPORT.svg and REPORT.pdf (< 64 KiB each) from results/measurements.json."""
from __future__ import annotations

import json
import math
from pathlib import Path

from reportlab.lib import colors
from reportlab.lib.pagesizes import letter
from reportlab.lib.styles import ParagraphStyle, getSampleStyleSheet
from reportlab.lib.units import inch
from reportlab.platypus import Paragraph, SimpleDocTemplate, Spacer, Table, TableStyle
from svglib.svglib import svg2rlg

ROOT = Path(__file__).resolve().parent
DATA = json.loads((ROOT / "results" / "measurements.json").read_text(encoding="utf-8"))
SVG_OUT = ROOT / "REPORT.svg"
PDF_OUT = ROOT / "REPORT.pdf"


def build_svg(d: dict) -> str:
    W, H = 960, 620
    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        '<rect width="100%" height="100%" fill="#ffffff"/>',
        '<style>',
        '  .title { font: bold 15px Helvetica, Arial, sans-serif; fill: #111827; }',
        '  .sub { font: 10.5px Helvetica, Arial, sans-serif; fill: #4b5563; }',
        '  .ptitle { font: bold 12px Helvetica, Arial, sans-serif; fill: #1f2937; }',
        '  .axis { stroke: #374151; stroke-width: 1.1; }',
        '  .grid { stroke: #e5e7eb; stroke-width: 0.7; stroke-dasharray: 2,2; }',
        '  .lbl { font: 9.5px Helvetica, Arial, sans-serif; fill: #374151; }',
        '  .ann { font: bold 9.5px Helvetica, Arial, sans-serif; fill: #111827; }',
        '</style>',
        '<text x="24" y="26" class="title">Wave 57D: Prime-Field E(F_p) Modular Symbols, Lift Conductor Floor &amp; Free-Lift Mordell-Weil Barrier</text>',
        '<text x="24" y="42" class="sub">EXP-PMSCF-001 | All empirical counts, slopes, and ratios tagged [pcc:unverified] | Lean 4 v4.34.1: 90 theorems, 0 sorry</text>',
    ]

    def panel_box(x0, y0, pw, ph, title):
        lines.append(f'<rect x="{x0}" y="{y0}" width="{pw}" height="{ph}" rx="6" fill="#f9fafb" stroke="#d1d5db" stroke-width="1"/>')
        lines.append(f'<text x="{x0 + 12}" y="{y0 + 18}" class="ptitle">{title}</text>')

    # ---------------- Panel A (top-left): Panel 1 Manin-Symbol |P^1(Z/NZ)| = psi(N) vs N ----------------
    x0, y0, pw, ph = 20, 56, 450, 265
    panel_box(x0, y0, pw, ph, "Panel 1: Live Manin-Symbol |P^1(Z/NZ)| = psi(N) (9/9 genera, 98/98 Hecke)")
    gx, gy, gw, gh = x0 + 50, y0 + 34, pw - 70, ph - 74
    lines.append(f'<line x1="{gx}" y1="{gy + gh}" x2="{gx + gw}" y2="{gy + gh}" class="axis"/>')
    lines.append(f'<line x1="{gx}" y1="{gy}" x2="{gx}" y2="{gy + gh}" class="axis"/>')
    for tick in [0, 12, 24, 36, 48]:
        yy = gy + gh - (tick / 52.0) * gh
        lines.append(f'<line x1="{gx}" y1="{yy:.1f}" x2="{gx + gw}" y2="{yy:.1f}" class="grid"/>')
        lines.append(f'<text x="{gx - 6}" y="{yy + 3:.1f}" text-anchor="end" class="lbl">{tick}</text>')
    # y = N reference
    lvl_data = d["panel1_levels"]
    bar_w = gw / len(lvl_data)
    for i, r in enumerate(lvl_data):
        cx = gx + (i + 0.5) * bar_w
        h_n = (r["level"] / 52.0) * gh
        h_psi = (r["p1_size"] / 52.0) * gh
        lines.append(f'<rect x="{cx - 14:.1f}" y="{gy + gh - h_psi:.1f}" width="13" height="{h_psi:.1f}" fill="#2563eb"/>')
        lines.append(f'<rect x="{cx + 1:.1f}" y="{gy + gh - h_n:.1f}" width="13" height="{h_n:.1f}" fill="#93c5fd"/>')
        lines.append(f'<text x="{cx:.1f}" y="{gy + gh + 13}" text-anchor="middle" class="lbl">N={r["level"]}</text>')
        lines.append(f'<text x="{cx - 7:.1f}" y="{gy + gh - h_psi - 3:.1f}" text-anchor="middle" class="lbl">{r["p1_size"]}</text>')
    lines.append(f'<rect x="{gx + 8}" y="{gy + 4}" width="10" height="8" fill="#2563eb"/>')
    lines.append(f'<text x="{gx + 22}" y="{gy + 12}" class="lbl">|P^1(Z/NZ)| = psi(N) (dim M_2)</text>')
    lines.append(f'<rect x="{gx + 175}" y="{gy + 4}" width="10" height="8" fill="#93c5fd"/>')
    lines.append(f'<text x="{gx + 189}" y="{gy + 12}" class="lbl">Conductor N (psi &gt; N)</text>')
    lines.append(f'<text x="{gx + gw - 4}" y="{gy + 28}" text-anchor="end" class="ann">Eichler-Shimura: 98/98 (100%)</text>')

    # ---------------- Panel B (top-right): Panel 2 H_50(p) ~ p^{6/5} & psi(rad_min) vs sqrt(p) ----------------
    x0, y0, pw, ph = 490, 56, 450, 265
    panel_box(x0, y0, pw, ph, "Panel 2: Global Lift Floor H_50 ~ p^1.198 & psi(rad) >> sqrt(p) (8..17b)")
    gx, gy, gw, gh = x0 + 56, y0 + 34, pw - 74, ph - 74
    lines.append(f'<line x1="{gx}" y1="{gy + gh}" x2="{gx + gw}" y2="{gy + gh}" class="axis"/>')
    lines.append(f'<line x1="{gx}" y1="{gy}" x2="{gx}" y2="{gy + gh}" class="axis"/>')
    bits_s = d["panel2_bit_summaries"]
    lx_min, lx_max = math.log10(150.0), math.log10(160000.0)
    ly_min, ly_max = 1.0, 7.0
    def sx2(v): return gx + (math.log10(v) - lx_min) / (lx_max - lx_min) * gw
    def sy2(v): return gy + gh - (math.log10(max(v, 10.0)) - ly_min) / (ly_max - ly_min) * gh
    for e in range(1, 8):
        yy = gy + gh - (e - ly_min) / (ly_max - ly_min) * gh
        lines.append(f'<line x1="{gx}" y1="{yy:.1f}" x2="{gx + gw}" y2="{yy:.1f}" class="grid"/>')
        lines.append(f'<text x="{gx - 6}" y="{yy + 3:.1f}" text-anchor="end" class="lbl">10^{e}</text>')
    for pv in [256, 1024, 4096, 16384, 65536]:
        xx = sx2(pv)
        lines.append(f'<text x="{xx:.1f}" y="{gy + gh + 13}" text-anchor="middle" class="lbl">2^{int(round(math.log2(pv)))}</text>')
    pts_h50 = " ".join(f"{sx2(b['mean_p']):.1f},{sy2(b['mean_h50']):.1f}" for b in bits_s)
    pts_psi = " ".join(f"{sx2(b['mean_p']):.1f},{sy2(b['mean_psi_min_overall']):.1f}" for b in bits_s)
    pts_rho = " ".join(f"{sx2(b['mean_p']):.1f},{sy2(math.sqrt(b['mean_p'])):.1f}" for b in bits_s)
    lines.append(f'<polyline fill="none" stroke="#dc2626" stroke-width="2" points="{pts_h50}"/>')
    lines.append(f'<polyline fill="none" stroke="#2563eb" stroke-width="2" points="{pts_psi}"/>')
    lines.append(f'<polyline fill="none" stroke="#059669" stroke-width="2" stroke-dasharray="5,3" points="{pts_rho}"/>')
    for b in bits_s:
        lines.append(f'<circle cx="{sx2(b["mean_p"]):.1f}" cy="{sy2(b["mean_h50"]):.1f}" r="2.7" fill="#dc2626"/>')
        lines.append(f'<circle cx="{sx2(b["mean_p"]):.1f}" cy="{sy2(b["mean_psi_min_overall"]):.1f}" r="2.7" fill="#2563eb"/>')
    lines.append(f'<text x="{gx + 8}" y="{gy + 14}" class="lbl" fill="#dc2626">H_50(p): slope {d["panel2_h50_log_slope"]:.4f} (theory 1.200)</text>')
    lines.append(f'<text x="{gx + 8}" y="{gy + 27}" class="lbl" fill="#2563eb">psi(rad_min): slope {d["panel2_psi_min_log_slope"]:.3f} (17b: {d["panel2_17b_psi_over_sqrtp"]:.0f}x sqrt(p))</text>')
    lines.append(f'<text x="{gx + 8}" y="{gy + 40}" class="lbl" fill="#059669">Pollard rho O(sqrt(p)): slope 0.500</text>')

    # ---------------- Panel C (bottom-left): Panel 3A Quadratic Denominator Digit Explosion ----------------
    x0, y0, pw, ph = 20, 336, 450, 265
    panel_box(x0, y0, pw, ph, "Panel 3A: Exact Mordell-Weil Denominator Digit Blowup (d([m]P)^3 ~ exp(c m^2))")
    gx, gy, gw, gh = x0 + 50, y0 + 34, pw - 70, ph - 74
    lines.append(f'<line x1="{gx}" y1="{gy + gh}" x2="{gx + gw}" y2="{gy + gh}" class="axis"/>')
    lines.append(f'<line x1="{gx}" y1="{gy}" x2="{gx}" y2="{gy + gh}" class="axis"/>')
    for tick in [0, 100, 200, 300, 400]:
        yy = gy + gh - (tick / 420.0) * gh
        lines.append(f'<line x1="{gx}" y1="{yy:.1f}" x2="{gx + gw}" y2="{yy:.1f}" class="grid"/>')
        lines.append(f'<text x="{gx - 6}" y="{yy + 3:.1f}" text-anchor="end" class="lbl">{tick}</text>')
    for m_tick in [5, 10, 15, 20, 25, 30]:
        xx = gx + (m_tick / 30.0) * gw
        lines.append(f'<text x="{xx:.1f}" y="{gy + gh + 13}" text-anchor="middle" class="lbl">m={m_tick}</text>')
    palette = ["#dc2626", "#2563eb", "#7c3aed", "#d97706", "#059669"]
    for idx, cr in enumerate(d["panel3_control3a_curves"]):
        col = palette[idx % len(palette)]
        pts = " ".join(
            f"{gx + (s['m'] / 30.0) * gw:.1f},{gy + gh - (s['y_den_digits'] / 420.0) * gh:.1f}"
            for s in cr["samples"]
        )
        lines.append(f'<polyline fill="none" stroke="{col}" stroke-width="1.9" points="{pts}"/>')
        ly = gy + 12 + idx * 13
        lines.append(f'<line x1="{gx + 8}" y1="{ly - 3}" x2="{gx + 22}" y2="{ly - 3}" stroke="{col}" stroke-width="2"/>')
        lines.append(f'<text x="{gx + 26}" y="{ly}" class="lbl">{cr["label"]} (N={cr["conductor"]}, r={cr["rank"]}, slope={cr["log_h_vs_log_m_slope"]:.2f}, m30={cr["max_m_y_den_digits"]}d)</text>')
    # 100-digit marker
    y100 = gy + gh - (100.0 / 420.0) * gh
    lines.append(f'<line x1="{gx}" y1="{y100:.1f}" x2="{gx + gw}" y2="{y100:.1f}" stroke="#9ca3af" stroke-dasharray="4,2"/>')
    lines.append(f'<text x="{gx + gw - 4}" y="{y100 - 4:.1f}" text-anchor="end" class="ann">389a1 m=15: 101 digits</text>')

    # ---------------- Panel D (bottom-right): Panel 3B Free-Lift S_lift vs W=16 Pollard rho S_rho ----------------
    x0, y0, pw, ph = 490, 336, 450, 265
    panel_box(x0, y0, pw, ph, "Panel 3B: Free-Lift Expected Work S_lift vs Matched W=16 Pollard rho (14..20b)")
    gx, gy, gw, gh = x0 + 50, y0 + 34, pw - 70, ph - 74
    lines.append(f'<line x1="{gx}" y1="{gy + gh}" x2="{gx + gw}" y2="{gy + gh}" class="axis"/>')
    lines.append(f'<line x1="{gx}" y1="{gy}" x2="{gx}" y2="{gy + gh}" class="axis"/>')
    t3b = d["panel3_target3b_bit_summaries"]
    for tick in [0, 10, 20, 30, 40]:
        yy = gy + gh - (tick / 44.0) * gh
        lines.append(f'<line x1="{gx}" y1="{yy:.1f}" x2="{gx + gw}" y2="{yy:.1f}" class="grid"/>')
        lines.append(f'<text x="{gx - 6}" y="{yy + 3:.1f}" text-anchor="end" class="lbl">{tick}</text>')
    def sx4(b_idx): return gx + (b_idx + 0.5) / len(t3b) * gw
    def sy4(v): return gy + gh - (v / 44.0) * gh
    pts_lift = " ".join(f"{sx4(i):.1f},{sy4(b['mean_lift_expected_s']):.1f}" for i, b in enumerate(t3b))
    pts_rho4 = " ".join(f"{sx4(i):.1f},{sy4(b['mean_rho_s']):.1f}" for i, b in enumerate(t3b))
    lines.append(f'<polyline fill="none" stroke="#dc2626" stroke-width="2.2" points="{pts_lift}"/>')
    lines.append(f'<polyline fill="none" stroke="#059669" stroke-width="2.2" points="{pts_rho4}"/>')
    for i, b in enumerate(t3b):
        cx = sx4(i)
        lines.append(f'<circle cx="{cx:.1f}" cy="{sy4(b["mean_lift_expected_s"]):.1f}" r="3.2" fill="#dc2626"/>')
        lines.append(f'<circle cx="{cx:.1f}" cy="{sy4(b["mean_rho_s"]):.1f}" r="3.2" fill="#059669"/>')
        lines.append(f'<text x="{cx:.1f}" y="{gy + gh + 13}" text-anchor="middle" class="lbl">{b["bits"]}b</text>')
        lines.append(f'<text x="{cx:.1f}" y="{sy4(b["mean_lift_expected_s"]) - 7:.1f}" text-anchor="middle" class="lbl">{b["lift_over_rho_ratio"]:.1f}x</text>')
    lines.append(f'<text x="{gx + 8}" y="{gy + 14}" class="lbl" fill="#dc2626">Free-lift search S_lift = (N/M_ball)/sqrt(N) (20b: {d["panel3_lift_expected_20b_s"]:.2f})</text>')
    lines.append(f'<text x="{gx + 8}" y="{gy + 27}" class="lbl" fill="#059669">Matched W=16 Pollard rho S_rho (120/120 ok, 20b: {d["panel3_rho_20b_s"]:.3f})</text>')
    lines.append(f'<text x="{gx + 8}" y="{gy + 40}" class="ann">Planted: 120/120 | Cold hits: 0/7,680 (exp 5.10, z=-2.26)</text>')

    lines.append("</svg>")
    return "\n".join(lines) + "\n"


def build_pdf(d: dict) -> None:
    doc = SimpleDocTemplate(
        str(PDF_OUT),
        pagesize=letter,
        leftMargin=0.55 * inch,
        rightMargin=0.55 * inch,
        topMargin=0.5 * inch,
        bottomMargin=0.5 * inch,
    )
    styles = getSampleStyleSheet()
    h1 = ParagraphStyle("H1", parent=styles["Heading1"], fontName="Helvetica-Bold", fontSize=13, spaceAfter=6)
    h2 = ParagraphStyle("H2", parent=styles["Heading2"], fontName="Helvetica-Bold", fontSize=10.5, spaceBefore=8, spaceAfter=4)
    body = ParagraphStyle("Body", parent=styles["BodyText"], fontName="Helvetica", fontSize=8.8, leading=11.5, spaceAfter=5)

    story = [
        Paragraph(
            "Wave 57D: Prime-Field E(F_p) Modular Parametrization, Manin Symbols, Lift Conductor Floor &amp; Mordell-Weil Barrier",
            h1,
        ),
        Paragraph(
            "<b>Study ID:</b> PRIME-MODULAR-SYMBOLS-CONDUCTOR-FLOOR-20261225 (EXP-PMSCF-001) &nbsp;|&nbsp; "
            "<b>Verdict:</b> CLOSED_OBSTRUCTED (falsifier_triggered=false) [pcc:unverified] &nbsp;|&nbsp; "
            "<b>Lean 4 v4.34.1:</b> 90 theorems, 0 sorry [pcc:unverified]",
            body,
        ),
        Paragraph(
            "We test whether characteristic-zero modular curves X_0(N_cond) -&gt; E, Manin symbols M_2(Gamma_0(N)), "
            "Hecke operators T_ell, or free small-conductor Mordell-Weil rational points can bypass generic LLL lifting "
            "height blowup to yield sub-Pollard-rho discrete logarithms on prime-order E(F_p). Every empirical count, "
            "slope, ratio, and finding below is tagged [pcc:unverified].",
            body,
        ),
    ]

    drawing = svg2rlg(str(SVG_OUT))
    if drawing is not None:
        scale = (7.4 * inch) / drawing.width
        drawing.width *= scale
        drawing.height *= scale
        drawing.scale(scale, scale)
        story.append(drawing)
        story.append(Spacer(1, 6))

    story.append(Paragraph("Headline Quantitative Findings [pcc:unverified]", h2))
    rows = [
        ["Panel", "Core Metric", "Measured Value [pcc:unverified]", "Theoretical / Barrier"],
        [
            "Panel 1 (Positive Control)",
            "dim S_2^+(Gamma_0(N)) & Eichler-Shimura",
            f"9/9 genera, 98/98 (100%) Hecke a_ell, |P^1|=psi(N)",
            "Exact match; dim M_2 = Omega(N)",
        ],
        [
            "Panel 2 (Lift Box 8..17b)",
            "H_50(p) slope & psi(rad_min)/sqrt(p)",
            f"1,157,325 unique j/Q; slope={d['panel2_h50_log_slope']:.4f} (R2={d['panel2_h50_log_r2']:.4f}); 17b: {d['panel2_17b_psi_over_sqrtp']:.1f}x",
            "H ~ p^{6/5}=1.20; gap Omega(p^{7/10})",
        ],
        [
            "Panel 3A (Control 14..22b)",
            "E(Q)->E(F_p) & denominator digit growth",
            f"1050/1050 (100%) homo; slopes 2.005..2.034; 389a1 m15=101d, m30=402d",
            "h_naive([m]P) ~ 2 h_hat m^2",
        ],
        [
            "Panel 3B (Target 14..20b)",
            "Free-lift search vs W=16 Pollard rho",
            f"Planted 120/120; Cold 0/7680 (exp {d['panel3_expected_cold_hits_total']:.2f}, z={d['panel3_cold_z_score']:.2f}); rho 120/120 S20={d['panel3_rho_20b_s']:.3f} vs lift {d['panel3_lift_expected_20b_s']:.2f} ({d['panel3_lift_over_rho_20b']:.2f}x)",
            "S_lift = Omega(sqrt(N)/(log N)^{r/2})",
        ],
        [
            "Panel 4 (Lean 4 v4.34.1)",
            "Zero-dep constructive formalization",
            "90 proved theorems, 0 sorry, standard axioms only (1.03s build)",
            "Omega(p^{6/5}), Omega(p^{7/10}), B=Omega(N^2)",
        ],
    ]
    tbl = Table(rows, colWidths=[1.35 * inch, 1.75 * inch, 2.55 * inch, 1.75 * inch])
    tbl.setStyle(
        TableStyle(
            [
                ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#1f2937")),
                ("TEXTCOLOR", (0, 0), (-1, 0), colors.white),
                ("FONTNAME", (0, 0), (-1, 0), "Helvetica-Bold"),
                ("FONTSIZE", (0, 0), (-1, -1), 7.4),
                ("GRID", (0, 0), (-1, -1), 0.4, colors.HexColor("#d1d5db")),
                ("ROWBACKGROUNDS", (0, 1), (-1, -1), [colors.white, colors.HexColor("#f9fafb")]),
                ("VALIGN", (0, 0), (-1, -1), "TOP"),
                ("LEFTPADDING", (0, 0), (-1, -1), 4),
                ("RIGHTPADDING", (0, 0), (-1, -1), 4),
                ("TOPPADDING", (0, 0), (-1, -1), 3),
                ("BOTTOMPADDING", (0, 0), (-1, -1), 3),
            ]
        )
    )
    story.append(tbl)
    doc.build(story)


if __name__ == "__main__":
    SVG_OUT.write_text(build_svg(DATA), encoding="utf-8")
    build_pdf(DATA)
    print(f"Wrote {SVG_OUT} ({SVG_OUT.stat().st_size} bytes) and {PDF_OUT} ({PDF_OUT.stat().st_size} bytes)")
