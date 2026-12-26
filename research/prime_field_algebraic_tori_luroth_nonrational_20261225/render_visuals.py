#!/usr/bin/env python3
"""Render clean vector REPORT.svg (< 32 KiB) and REPORT.pdf (< 64 KiB) for Wave 89B."""

import json
import math
from pathlib import Path

from reportlab.lib import colors
from reportlab.lib.pagesizes import letter
from reportlab.lib.styles import ParagraphStyle, getSampleStyleSheet
from reportlab.lib.units import inch
from reportlab.platypus import Paragraph, SimpleDocTemplate, Spacer, Table, TableStyle


STUDY_DIR = Path(__file__).resolve().parent
REPO_ROOT = STUDY_DIR.parent.parent
RESULTS_PATH = REPO_ROOT / "benchmarks" / "20261225-prime-algebraic-tori-luroth-nonrational" / "results.json"
SVG_PATH = STUDY_DIR / "REPORT.svg"
PDF_PATH = STUDY_DIR / "REPORT.pdf"


def build_svg(d: dict) -> str:
    p1 = d["panel1_summary"]
    p2 = d["panel2_summary"]
    p3a = d["panel3a_summary"]
    p3b = d["panel3b_summary"]
    p4 = d["panel4_summary"]

    w, h = 1120, 740
    out = [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {w} {h}" width="{w}" height="{h}">',
        '<style>',
        '  .bg { fill: #f8fafc; }',
        '  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1.2; rx: 8; }',
        '  .title { font: 700 18px system-ui, -apple-system, sans-serif; fill: #0f172a; }',
        '  .sub { font: 400 12px system-ui, -apple-system, sans-serif; fill: #475569; }',
        '  .ptitle { font: 700 13.5px system-ui, -apple-system, sans-serif; fill: #0f172a; }',
        '  .ax { stroke: #64748b; stroke-width: 1; }',
        '  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }',
        '  .lbl { font: 400 10.5px system-ui, -apple-system, sans-serif; fill: #334155; }',
        '  .bold { font: 700 11px system-ui, -apple-system, sans-serif; fill: #0f172a; }',
        '  .mono { font: 600 10.5px ui-monospace, monospace; fill: #0f172a; }',
        '</style>',
        f'<rect class="bg" x="0" y="0" width="{w}" height="{h}"/>',
        '<text class="title" x="24" y="32">Wave 89B: Algebraic Tori T_2 / T_6 Rationality vs Prime-Field E(F_p) Luroth Non-Rationality Wall</text>',
        '<text class="sub" x="24" y="50">EXP-PXT6-001 | Zero-dep Rust (0.221 s, commit_dirty=false) + 163-theorem Core Lean 4 (v4.34.1, 0 sorry) [pcc:unverified]</text>',
    ]

    # Four panel cards: 2x2 grid
    panels = [
        (20, 64, 530, 318),
        (570, 64, 530, 318),
        (20, 400, 530, 318),
        (570, 400, 530, 318),
    ]
    for (x, y, pw, ph) in panels:
        out.append(f'<rect class="card" x="{x}" y="{y}" width="{pw}" height="{ph}"/>')

    # ------------------------------------------------------------------
    # Panel A (Top-Left): Live T_2 Z[i] IC vs T_2 Pollard Rho (log2 ops vs log2 N)
    # ------------------------------------------------------------------
    px, py = 20, 64
    out.append(f'<text class="ptitle" x="{px+16}" y="{py+24}">A. Positive Control: T_2(F_p) Z[i] Sieve IC vs Pollard Rho (20 primes)</text>')
    gx0, gy0, gw, gh = px + 62, py + 44, 444, 214
    x_min, x_max = 9.0, 20.5
    y_min, y_max = 6.0, 15.0

    def map_a(lx: float, ly: float) -> tuple[float, float]:
        sx = gx0 + (lx - x_min) / (x_max - x_min) * gw
        sy = gy0 + gh - (ly - y_min) / (y_max - y_min) * gh
        return sx, sy

    for tx in [10, 12, 14, 16, 18, 20]:
        sx, _ = map_a(tx, y_min)
        out.append(f'<line class="grid" x1="{sx:.1f}" y1="{gy0}" x2="{sx:.1f}" y2="{gy0+gh}"/>')
        out.append(f'<text class="lbl" x="{sx:.1f}" y="{gy0+gh+16}" text-anchor="middle">{tx}</text>')
    for ty in [6, 8, 10, 12, 14]:
        _, sy = map_a(x_min, ty)
        out.append(f'<line class="grid" x1="{gx0}" y1="{sy:.1f}" x2="{gx0+gw}" y2="{sy:.1f}"/>')
        out.append(f'<text class="lbl" x="{gx0-8}" y="{sy+4:.1f}" text-anchor="end">{ty}</text>')
    out.append(f'<line class="ax" x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}"/>')
    out.append(f'<line class="ax" x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}"/>')
    out.append(f'<text class="lbl" x="{gx0+gw/2:.1f}" y="{gy0+gh+34}" text-anchor="middle">log2(N)  [prime subgroup order N = (p+1)/4]</text>')
    out.append(f'<text class="lbl" x="{px+18}" y="{gy0+gh/2:.1f}" text-anchor="middle" transform="rotate(-90 {px+18} {gy0+gh/2:.1f})">log2(ops)</text>')

    # Regression lines
    ic_fit = p1["t2_ic_ops_ols"]
    rho_fit = p1["t2_rho_fmul_ols"]
    x1a, y1a = map_a(9.1, ic_fit["intercept"] + ic_fit["slope"] * 9.1)
    x2a, y2a = map_a(20.1, ic_fit["intercept"] + ic_fit["slope"] * 20.1)
    out.append(f'<line x1="{x1a:.1f}" y1="{y1a:.1f}" x2="{x2a:.1f}" y2="{y2a:.1f}" stroke="#0284c7" stroke-width="2.2"/>')
    x1b, y1b = map_a(9.1, rho_fit["intercept"] + rho_fit["slope"] * 9.1)
    x2b, y2b = map_a(20.1, rho_fit["intercept"] + rho_fit["slope"] * 20.1)
    out.append(f'<line x1="{x1b:.1f}" y1="{y1b:.1f}" x2="{x2b:.1f}" y2="{y2b:.1f}" stroke="#dc2626" stroke-width="2.2" stroke-dasharray="6,3"/>')

    for row in d["panel1_rows"]:
        lx = math.log2(row["n"])
        sx, sy_ic = map_a(lx, math.log2(row["ic_total_ops"]))
        _, sy_rho = map_a(lx, math.log2(row["rho_mean_fmul"]))
        out.append(f'<circle cx="{sx:.1f}" cy="{sy_ic:.1f}" r="3.6" fill="#0284c7" stroke="#fff" stroke-width="0.7"/>')
        out.append(f'<rect x="{sx-3.2:.1f}" y="{sy_rho-3.2:.1f}" width="6.4" height="6.4" fill="#dc2626" stroke="#fff" stroke-width="0.7"/>')

    # Legend A
    out.append(f'<rect x="{gx0+10}" y="{gy0+6}" width="272" height="44" fill="#f8fafc" stroke="#cbd5e1" rx="4"/>')
    out.append(f'<circle cx="{gx0+22}" cy="{gy0+20}" r="4" fill="#0284c7"/>')
    out.append(f'<text class="mono" x="{gx0+32}" y="{gy0+24}">T_2 Z[i] IC: OLS={ic_fit["slope"]:.4f} (20/20)</text>')
    out.append(f'<rect x="{gx0+18}" y="{gy0+32}" width="8" height="8" fill="#dc2626"/>')
    out.append(f'<text class="mono" x="{gx0+32}" y="{gy0+40}">T_2 W=16 Rho: OLS={rho_fit["slope"]:.4f} (80/80)</text>')

    # ------------------------------------------------------------------
    # Panel B (Top-Right): Linear Complexity Chasm (T_2 LC=2, T_6 LC=3 vs E(F_p) LC ~ N/2)
    # ------------------------------------------------------------------
    px, py = 570, 64
    out.append(f'<text class="ptitle" x="{px+16}" y="{py+24}">B. F_p Linear-Complexity Wall: T_2 (LC=2) &amp; T_6 (LC=3) vs E(F_p) (LC ~ N/2)</text>')
    gx0, gy0, gw, gh = px + 62, py + 44, 444, 214
    x_min_b, x_max_b = 450.0, 2050.0
    y_min_b, y_max_b = 0.0, 1050.0

    def map_b(xv: float, yv: float) -> tuple[float, float]:
        sx = gx0 + (xv - x_min_b) / (x_max_b - x_min_b) * gw
        sy = gy0 + gh - (yv - y_min_b) / (y_max_b - y_min_b) * gh
        return sx, sy

    for tx in [500, 1000, 1500, 2000]:
        sx, _ = map_b(tx, 0)
        out.append(f'<line class="grid" x1="{sx:.1f}" y1="{gy0}" x2="{sx:.1f}" y2="{gy0+gh}"/>')
        out.append(f'<text class="lbl" x="{sx:.1f}" y="{gy0+gh+16}" text-anchor="middle">{tx}</text>')
    for ty in [0, 250, 500, 750, 1000]:
        _, sy = map_b(x_min_b, ty)
        out.append(f'<line class="grid" x1="{gx0}" y1="{sy:.1f}" x2="{gx0+gw}" y2="{sy:.1f}"/>')
        out.append(f'<text class="lbl" x="{gx0-8}" y="{sy+4:.1f}" text-anchor="end">{ty}</text>')
    out.append(f'<line class="ax" x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}"/>')
    out.append(f'<line class="ax" x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}"/>')
    out.append(f'<text class="lbl" x="{gx0+gw/2:.1f}" y="{gy0+gh+34}" text-anchor="middle">Prime Group Order N  (Panel 3A: 16 curves, 9b..11b)</text>')
    out.append(f'<text class="lbl" x="{px+18}" y="{gy0+gh/2:.1f}" text-anchor="middle" transform="rotate(-90 {px+18} {gy0+gh/2:.1f})">Linear Complexity LC</text>')

    # N/2 reference line
    lx1, ly1 = map_b(500, 250)
    lx2, ly2 = map_b(2000, 1000)
    out.append(f'<line x1="{lx1:.1f}" y1="{ly1:.1f}" x2="{lx2:.1f}" y2="{ly2:.1f}" stroke="#7c3aed" stroke-width="2"/>')
    # Flat lines for T_2 (LC=2) and T_6 (LC=3)
    tx1, ty2 = map_b(500, 2)
    tx2, _ = map_b(2000, 2)
    out.append(f'<line x1="{tx1:.1f}" y1="{ty2:.1f}" x2="{tx2:.1f}" y2="{ty2:.1f}" stroke="#059669" stroke-width="2.5"/>')

    for row in d["panel3a_rows"]:
        sx, sy = map_b(row["n"], row["lc_fp"])
        out.append(f'<circle cx="{sx:.1f}" cy="{sy:.1f}" r="4" fill="#7c3aed" stroke="#fff" stroke-width="0.8"/>')

    out.append(f'<rect x="{gx0+10}" y="{gy0+6}" width="290" height="58" fill="#f8fafc" stroke="#cbd5e1" rx="4"/>')
    out.append(f'<circle cx="{gx0+22}" cy="{gy0+20}" r="4" fill="#7c3aed"/>')
    out.append(f'<text class="mono" x="{gx0+32}" y="{gy0+24}">E(F_p) x([k]G): LC/N=0.4990..0.4997 (16/16)</text>')
    out.append(f'<text class="mono" x="{gx0+32}" y="{gy0+39}">  OLS={p3a["lc_vs_n_ols"]["slope"]:.4f}, R^2={p3a["lc_vs_n_ols"]["r2"]:.6f}</text>')
    out.append(f'<line x1="{gx0+16}" y1="{gy0+52}" x2="{gx0+28}" y2="{gy0+52}" stroke="#059669" stroke-width="2.8"/>')
    out.append(f'<text class="mono" x="{gx0+32}" y="{gy0+56}">T_2 LC=2 (20/20), T_6 XTR LC=3 (16/16)</text>')

    # ------------------------------------------------------------------
    # Panel C (Bottom-Left): Cold E(F_p) Rational-Embedding Leakage vs T_2 Control
    # ------------------------------------------------------------------
    px, py = 20, 400
    out.append(f'<text class="ptitle" x="{px+16}" y="{py+24}">C. Rational-Embedding Leakage (28,000 Cold EC Pts) &amp; Torus Controls</text>')
    bars = [
        ("T_2 Cayley Bijection", 1.0, "#0284c7", f"{p1['cayley_verified']}/{p1['cayley_total']} (100%)"),
        ("T_6 CEILIDH 3x Map", 1.0, "#0891b2", f"{p2['ceilidh_verified']}/{p2['ceilidh_total']} (100%)"),
        ("T_2 Parity Ctrl MI", p1["t2_parity_ctrl_mi_bc"], "#059669", f"{p1['t2_parity_ctrl_mi_bc']:.4f} bits"),
        ("Cold EC Cayley MI_bc", p3b["cayley_chi_mi_bc"], "#dc2626", f"{p3b['cayley_chi_mi_bc']:.6f} bits (AUC={p3b['cayley_trace_auc']:.4f})"),
        ("Cold EC Rec d<=8", 0.0, "#dc2626", "0/28 curves (10 hits vs 9.88 null)"),
        ("Cold EC XTR/T_2 Probes", 0.0, "#dc2626", f"{p4['ec_xtr_probe_recoveries']}/28 XTR, {p4['ec_t2_cayley_transfer_recoveries']}/28 Cayley"),
    ]
    bx0, by0, bw = px + 168, py + 48, 220
    for idx_b, (label, val, col, note) in enumerate(bars):
        yy = by0 + idx_b * 41
        out.append(f'<text class="lbl" x="{bx0-8}" y="{yy+16}" text-anchor="end">{label}</text>')
        out.append(f'<rect x="{bx0}" y="{yy+4}" width="{bw}" height="18" fill="#f1f5f9" stroke="#cbd5e1" rx="3"/>')
        fill_w = max(2.0, val * bw) if val > 0 else 2.0
        out.append(f'<rect x="{bx0}" y="{yy+4}" width="{fill_w:.1f}" height="18" fill="{col}" rx="3"/>')
        out.append(f'<text class="mono" x="{bx0+bw+8}" y="{yy+17}">{note}</text>')

    # ------------------------------------------------------------------
    # Panel D (Bottom-Right): Cold E(F_p) W=16 Pollard Rho Scaling (112/112 verified)
    # ------------------------------------------------------------------
    px, py = 570, 400
    out.append(f'<text class="ptitle" x="{px+16}" y="{py+24}">D. Cold E(F_p) W=16 Pollard Rho (112/112 Verified, 752 B O(1) RAM)</text>')
    gx0, gy0, gw, gh = px + 62, py + 44, 444, 214
    x_min_d, x_max_d = 11.2, 18.4
    y_min_d, y_max_d = 4.5, 11.0

    def map_d(lx: float, ly: float) -> tuple[float, float]:
        sx = gx0 + (lx - x_min_d) / (x_max_d - x_min_d) * gw
        sy = gy0 + gh - (ly - y_min_d) / (y_max_d - y_min_d) * gh
        return sx, sy

    for tx in [12, 13, 14, 15, 16, 17, 18]:
        sx, _ = map_d(tx, y_min_d)
        out.append(f'<line class="grid" x1="{sx:.1f}" y1="{gy0}" x2="{sx:.1f}" y2="{gy0+gh}"/>')
        out.append(f'<text class="lbl" x="{sx:.1f}" y="{gy0+gh+16}" text-anchor="middle">{tx}</text>')
    for ty in [5, 6, 7, 8, 9, 10, 11]:
        _, sy = map_d(x_min_d, ty)
        out.append(f'<line class="grid" x1="{gx0}" y1="{sy:.1f}" x2="{gx0+gw}" y2="{sy:.1f}"/>')
        out.append(f'<text class="lbl" x="{gx0-8}" y="{sy+4:.1f}" text-anchor="end">{ty}</text>')
    out.append(f'<line class="ax" x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}"/>')
    out.append(f'<line class="ax" x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}"/>')
    out.append(f'<text class="lbl" x="{gx0+gw/2:.1f}" y="{gy0+gh+34}" text-anchor="middle">log2(N)  [28 cold prime-order E(F_p) curves, 12b..18b]</text>')
    out.append(f'<text class="lbl" x="{px+18}" y="{gy0+gh/2:.1f}" text-anchor="middle" transform="rotate(-90 {px+18} {gy0+gh/2:.1f})">log2(mean EC steps)</text>')

    ec_fit = p4["cold_ec_rho_steps_ols"]
    x1d, y1d = map_d(11.4, ec_fit["intercept"] + ec_fit["slope"] * 11.4)
    x2d, y2d = map_d(18.2, ec_fit["intercept"] + ec_fit["slope"] * 18.2)
    out.append(f'<line x1="{x1d:.1f}" y1="{y1d:.1f}" x2="{x2d:.1f}" y2="{y2d:.1f}" stroke="#ea580c" stroke-width="2.2"/>')

    for row in d["panel4_ec_rows"]:
        lx = math.log2(row["n"])
        ly = math.log2(row["rho_mean_steps"])
        sx, sy = map_d(lx, ly)
        out.append(f'<circle cx="{sx:.1f}" cy="{sy:.1f}" r="3.8" fill="#ea580c" stroke="#fff" stroke-width="0.7"/>')

    out.append(f'<rect x="{gx0+10}" y="{gy0+6}" width="310" height="58" fill="#f8fafc" stroke="#cbd5e1" rx="4"/>')
    out.append(f'<circle cx="{gx0+22}" cy="{gy0+20}" r="4" fill="#ea580c"/>')
    out.append(f'<text class="mono" x="{gx0+32}" y="{gy0+24}">Cold EC W=16 Rho: OLS={ec_fit["slope"]:.4f} [0.438,0.655]</text>')
    out.append(f'<text class="mono" x="{gx0+32}" y="{gy0+39}">  112/112 verified, {p4["cold_ec_rho_max_bytes"]} B O(1) RAM</text>')
    out.append(f'<text class="mono" x="{gx0+32}" y="{gy0+55}">XTR Probe: 0/28 | T_2 Cayley Transfer: 0/28</text>')

    out.append('</svg>\n')
    return "\n".join(out)


def build_pdf(d: dict) -> None:
    p1 = d["panel1_summary"]
    p2 = d["panel2_summary"]
    p3a = d["panel3a_summary"]
    p3b = d["panel3b_summary"]
    p4 = d["panel4_summary"]

    doc = SimpleDocTemplate(
        str(PDF_PATH),
        pagesize=letter,
        leftMargin=0.6 * inch,
        rightMargin=0.6 * inch,
        topMargin=0.55 * inch,
        bottomMargin=0.55 * inch,
        title="Wave 89B Report: Algebraic Tori vs Prime-Field E(F_p) Luroth Non-Rationality Wall",
    )
    styles = getSampleStyleSheet()
    title_st = ParagraphStyle("T", parent=styles["Title"], fontSize=14, leading=18, spaceAfter=6)
    h2_st = ParagraphStyle("H2", parent=styles["Heading2"], fontSize=11, leading=14, spaceBefore=8, spaceAfter=4)
    body_st = ParagraphStyle("B", parent=styles["BodyText"], fontSize=9, leading=12.5, spaceAfter=4)

    story = [
        Paragraph(
            "Wave 89B: Algebraic Tori (T_2 LUC Cayley &amp; T_6 XTR/CEILIDH) vs Genus-1 Prime-Field E(F_p) Luroth Non-Rationality Wall",
            title_st,
        ),
        Paragraph(
            "Study ID: PRIME-ALGEBRAIC-TORI-T2-T6-LUROTH-NONRATIONAL-EC-20261225 (EXP-PXT6-001) | "
            "Clean-tree benchrec 20261226T1128Z (0.221 s, commit_dirty=false) | "
            "Lean 4 v4.34.1: 163 theorems, 0 sorry. All empirical quantities are [pcc:unverified].",
            body_st,
        ),
        Spacer(1, 4),
        Paragraph("1. Five-Panel Summary Table [pcc:unverified]", h2_st),
    ]

    summary_rows = [
        ["Panel / Arm", "Corpus / Scope", "Key Metric [pcc:unverified]", "Verdict"],
        [
            "P1: T_2 Cayley + Lucas",
            "20 primes (12..22b)",
            f"Cayley {p1['cayley_verified']}/{p1['cayley_total']}, Lucas {p1['lucas_verified']}/{p1['lucas_checks']}, LC=2 on {p1['lc2_exact_primes']}/20",
            "100% Exact",
        ],
        [
            "P1: T_2 Z[i] Sieve IC",
            "20 primes (N=(p+1)/4)",
            f"20/20 verified, ops OLS {p1['t2_ic_ops_ols']['slope']:.4f} [{p1['t2_ic_ops_ols']['ci95_low']:.3f},{p1['t2_ic_ops_ols']['ci95_high']:.3f}]",
            "Sub-Rho (<0.35)",
        ],
        [
            "P1: T_2 W=16 Rho",
            "20 primes x 4 seeds",
            f"{p1['t2_rho_verified']}/{p1['t2_rho_total']} verified, OLS {p1['t2_rho_steps_ols']['slope']:.4f} (beaten by IC at 22b)",
            "Theta(sqrt(N))",
        ],
        [
            "P2: T_6 XTR + CEILIDH",
            "16 primes (8..14b)",
            f"XTR {p2['xtr_verified']}/{p2['xtr_checks']}, LC=3 on {p2['lc3_exact_primes']}/16, CEILIDH {p2['ceilidh_verified']}/{p2['ceilidh_total']} (3x)",
            "100% Exact",
        ],
        [
            "P3A: E(F_p) F_p-BM",
            "16 curves (9..11b)",
            f"{p3a['in_band_049_051']}/16 in [0.49,0.51] ({p3a['min_lc_over_n']:.4f}..{p3a['max_lc_over_n']:.4f}), OLS {p3a['lc_vs_n_ols']['slope']:.4f}, R^2={p3a['lc_vs_n_ols']['r2']:.6f}",
            "Maximal Wall",
        ],
        [
            "P3B: Cold EC Audit",
            "28 curves (28k pts)",
            f"Rec d<=8: 0/28; AUC={p3b['cayley_trace_auc']:.5f}; MI_bc={p3b['cayley_chi_mi_bc']:.6f} vs T_2 ctrl {p1['t2_parity_ctrl_mi_bc']:.4f}",
            "Zero Leakage",
        ],
        [
            "P4: Cold EC W=16 Rho",
            "28 curves x 4 seeds",
            f"{p4['cold_ec_rho_verified']}/{p4['cold_ec_rho_total']} verified, OLS {p4['cold_ec_rho_steps_ols']['slope']:.4f}, {p4['cold_ec_rho_max_bytes']} B O(1) RAM",
            "Wins Cold EC",
        ],
        [
            "P4: XTR / T_2 Probes",
            "28 cold EC curves",
            f"XTR probe: {p4['ec_xtr_probe_recoveries']}/28; T_2 Cayley transfer: {p4['ec_t2_cayley_transfer_recoveries']}/28 (28/28 T_2 solved)",
            "0/28 Transfer",
        ],
        [
            "P5: Core Lean 4",
            "v4.34.1 zero-dep",
            "163 theorems, 0 sorry, [propext, Quot.sound] only, 2.74 s build",
            "Certified",
        ],
    ]
    tbl = Table(summary_rows, colWidths=[1.45 * inch, 1.35 * inch, 3.35 * inch, 1.15 * inch])
    tbl.setStyle(
        TableStyle(
            [
                ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#0f172a")),
                ("TEXTCOLOR", (0, 0), (-1, 0), colors.white),
                ("FONTNAME", (0, 0), (-1, 0), "Helvetica-Bold"),
                ("FONTSIZE", (0, 0), (-1, -1), 7.8),
                ("GRID", (0, 0), (-1, -1), 0.4, colors.HexColor("#cbd5e1")),
                ("ROWBACKGROUNDS", (0, 1), (-1, -1), [colors.white, colors.HexColor("#f8fafc")]),
                ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
                ("TOPPADDING", (0, 0), (-1, -1), 3.5),
                ("BOTTOMPADDING", (0, 0), (-1, -1), 3.5),
            ]
        )
    )
    story.append(tbl)
    story.append(Spacer(1, 8))

    story.append(Paragraph("2. Representative T_2(F_p) Z[i] Sieve IC vs Matched Pollard Rho Rows [pcc:unverified]", h2_st))
    p1_tbl_rows = [["Bits", "Prime p", "Order N", "FB |B|", "IC Ops", "Rho Fmul", "Ratio (Rho/IC)"]]
    for idx in [0, 4, 12, 16, 18, 19]:
        r = d["panel1_rows"][idx]
        ratio = r["rho_mean_fmul"] / max(1, r["ic_total_ops"])
        p1_tbl_rows.append([
            f"{r['bits']}b",
            f"{r['p']:,}",
            f"{r['n']:,}",
            f"{r['ic_fb_size']} (B={r['ic_fb_bound']})",
            f"{r['ic_total_ops']:,}",
            f"{r['rho_mean_fmul']:,.1f}",
            f"{ratio:.2f}x",
        ])
    t2 = Table(p1_tbl_rows, colWidths=[0.6 * inch, 1.1 * inch, 1.0 * inch, 1.15 * inch, 1.0 * inch, 1.15 * inch, 1.3 * inch])
    t2.setStyle(
        TableStyle(
            [
                ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#1e293b")),
                ("TEXTCOLOR", (0, 0), (-1, 0), colors.white),
                ("FONTNAME", (0, 0), (-1, 0), "Helvetica-Bold"),
                ("FONTSIZE", (0, 0), (-1, -1), 8),
                ("GRID", (0, 0), (-1, -1), 0.4, colors.HexColor("#cbd5e1")),
                ("ALIGN", (1, 1), (-1, -1), "RIGHT"),
                ("ROWBACKGROUNDS", (0, 1), (-1, -1), [colors.white, colors.HexColor("#f8fafc")]),
                ("TOPPADDING", (0, 0), (-1, -1), 3),
                ("BOTTOMPADDING", (0, 0), (-1, -1), 3),
            ]
        )
    )
    story.append(t2)
    story.append(Spacer(1, 8))

    story.append(Paragraph("3. Geometric Mechanism & Lean 4 Certification [pcc:unverified]", h2_st))
    story.append(
        Paragraph(
            "Algebraic tori T_2(F_p) and T_6(F_p) are rational varieties (A^1 <-> T_2 via Cayley, A^2 <-> T_6 via "
            "Rubin-Silverberg CEILIDH). Rationality enables lossless coordinate compression (2x and 3x), forces Frobenius "
            "traces into constant-order Vieta linear recurrences (LC = 2 Lucas, LC = 3 XTR), and allows 2D Gauss lattice "
            "reduction on L_t = {(u, v) : u = t v mod p} to lift T_2 elements to Gaussian integers of norm O(p) (half "
            "the bit-length of F_{p^2}), driving live sub-rho Z[i] index calculus (OLS 0.2661 << 0.50). By Riemann-Hurwitz "
            "and Luroth's theorem (machine-checked in lean/AlgebraicToriLurothNonRationalityWall.lean across 163 theorems, "
            "0 sorry), genus-1 prime-order E(F_p) admits no non-constant rational map P^1 -> E, its abscissas saturate "
            "maximal F_p linear complexity LC / N in [0.4990, 0.4997] (OLS 1.0010, R^2 = 1.000000), and all low-order "
            "recurrence and Cayley-transfer probes achieve 0/28 recoveries against 112/112 verified O(1)-RAM W=16 Pollard rho solves.",
            body_st,
        )
    )
    doc.build(story)


def main() -> None:
    d = json.loads(RESULTS_PATH.read_text())
    SVG_PATH.write_text(build_svg(d))
    build_pdf(d)
    print(f"Wrote {SVG_PATH} ({SVG_PATH.stat().st_size} bytes) and {PDF_PATH} ({PDF_PATH.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
