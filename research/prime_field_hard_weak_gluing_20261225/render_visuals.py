#!/usr/bin/env python3
"""Render compact (<64 KiB) REPORT.svg and REPORT.pdf visuals for Wave 49C."""
from __future__ import annotations

import collections
import csv
import json
import math
import os
import zlib

STUDY_DIR = os.path.dirname(os.path.abspath(__file__))
RES_DIR = os.path.join(STUDY_DIR, "results")


def load_data():
    with open(os.path.join(RES_DIR, "summary.json")) as f:
        summary = json.load(f)
    by_bit = collections.defaultdict(list)
    with open(os.path.join(RES_DIR, "panel4_e2e.csv")) as f:
        for r in csv.DictReader(f):
            by_bit[int(r["bits"])].append(r)
    bits = sorted(by_bit)
    agg = []
    for b in bits:
        rs = by_bit[b]
        n = len(rs)
        agg.append({
            "bits": b,
            "mean_n": sum(int(r["n_hard"]) for r in rs) / n,
            "rho_ops": sum(int(r["rho_ops"]) for r in rs) / n,
            "coset_ops": sum(int(r["coset_ops"]) for r in rs) / n,
            "rho_fmuls": sum(int(r["rho_fmuls"]) for r in rs) / n,
            "coset_fmuls": sum(int(r["coset_fmuls"]) for r in rs) / n,
            "rho_us": sum(float(r["rho_wall_us"]) for r in rs) / n,
            "coset_us": sum(float(r["coset_wall_us"]) for r in rs) / n,
        })
    return summary, agg


def render_svg(summary: dict, agg: list[dict]) -> str:
    W, H = 920, 560
    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}" font-family="DejaVu Sans, Arial, sans-serif">',
        '<rect width="100%" height="100%" fill="#ffffff"/>',
        '<text x="460" y="28" text-anchor="middle" font-size="16" font-weight="bold" fill="#111827">Wave 49C: Hard-to-Weak Split-Jacobian (2,2) Gluing on Prime-Field E(F_p) [pcc:unverified]</text>',
        '<text x="460" y="46" text-anchor="middle" font-size="11" fill="#4b5563">28 explicit smooth genus-2 curves (12..18b): 100% weak-factor controls pass; 0 leakage across Channels 1-3; Lean 4: 65 theorems, 0 sorry</text>',
    ]

    # Panel A (top-left): Positive Control vs Hard-Factor Leakage (Channels 1 & 2)
    px, py, pw, ph = 40, 68, 405, 208
    parts.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" rx="6" fill="#f9fafb" stroke="#d1d5db"/>')
    parts.append(f'<text x="{px+12}" y="{py+20}" font-size="12" font-weight="bold" fill="#111827">A. Channels 1-2: Weak Control vs Hard Leakage</text>')
    bars = [
        ("Ch1 p-adic E_aux 1-query DLP", 100.0, "#059669", "1400/1400"),
        ("Ch1 Hard ell_2 nonzero rate", 0.0, "#dc2626", "0/1400 (MI=0)"),
        ("Ch2 MOV E_aux Tate DLP", 100.0, "#2563eb", "2800/2800"),
        ("Ch2 Hard e_ell != 1 rate", 0.0, "#dc2626", "0/2800"),
        ("Ch2 Shared 2-torsion on G", 0.0, "#dc2626", "0/224"),
    ]
    bx = px + 185
    bw_max = 140
    for idx, (lbl, pct, col, val_txt) in enumerate(bars):
        by = py + 42 + idx * 31
        parts.append(f'<text x="{bx-8}" y="{by+13}" text-anchor="end" font-size="10" fill="#1f2937">{lbl}</text>')
        parts.append(f'<rect x="{bx}" y="{by}" width="{bw_max}" height="18" rx="3" fill="#e5e7eb"/>')
        w = max(2, int(bw_max * pct / 100.0)) if pct > 0 else 2
        parts.append(f'<rect x="{bx}" y="{by}" width="{w}" height="18" rx="3" fill="{col}"/>')
        parts.append(f'<text x="{bx+bw_max+6}" y="{by+13}" font-size="9.5" font-weight="bold" fill="{col}">{val_txt}</text>')

    # Panel B (top-right): Panel 1 & Panel 4A Coset Conservation Summary
    px2, py2, pw2, ph2 = 475, 68, 405, 208
    parts.append(f'<rect x="{px2}" y="{py2}" width="{pw2}" height="{ph2}" rx="6" fill="#f9fafb" stroke="#d1d5db"/>')
    parts.append(f'<text x="{px2+12}" y="{py2+20}" font-size="12" font-weight="bold" fill="#111827">B. Gluing &amp; Free-R_aux Coset Conservation</text>')
    rows_b = [
        ("Panel 1: Smooth C/F_p + Phi hom + Phi_hat", "28/28 curves, 2800/2800 (100%)", "#059669"),
        ("Panel 1: Cofactor-4 x Anom 2-torsion block", "14/14 Frobenius mismatch", "#d97706"),
        ("Panel 4A: Smooth divisors audited (12..15b)", "156,800 divisors, 0 violations", "#059669"),
        ("Panel 4A: Prime-order x Anom coset ratio", "419/419 = 1.000 (exact iff)", "#2563eb"),
        ("Panel 4A: Cofactor-4 x SS k=2 coset ratio", "555/555 = 1.000 (reciprocity)", "#2563eb"),
        ("Panel 5: Core Lean 4.34.1 formalization", "65 theorems, 0 sorry, 2 axioms", "#7c3aed"),
    ]
    for idx, (k, v, col) in enumerate(rows_b):
        ry = py2 + 44 + idx * 26
        parts.append(f'<text x="{px2+14}" y="{ry}" font-size="10" fill="#374151">{k}</text>')
        parts.append(f'<text x="{px2+pw2-12}" y="{ry}" text-anchor="end" font-size="10" font-weight="bold" fill="{col}">{v}</text>')

    # Panel C (bottom-left): Log-Log E2E Group Ops Scaling (12..18b)
    px3, py3, pw3, ph3 = 40, 294, 405, 240
    parts.append(f'<rect x="{px3}" y="{py3}" width="{pw3}" height="{ph3}" rx="6" fill="#f9fafb" stroke="#d1d5db"/>')
    parts.append(f'<text x="{px3+12}" y="{py3+20}" font-size="12" font-weight="bold" fill="#111827">C. E2E Group Ops Scaling (12..18b, 224 Solves)</text>')
    gx, gy, gw, gh = px3 + 52, py3 + 38, 332, 155
    parts.append(f'<rect x="{gx}" y="{gy}" width="{gw}" height="{gh}" fill="#ffffff" stroke="#cbd5e1"/>')
    x_min, x_max = 10.5, 17.0
    y_min, y_max = 6.0, 13.0
    map_x = lambda lx: gx + (lx - x_min) / (x_max - x_min) * gw
    map_y = lambda ly: gy + gh - (ly - y_min) / (y_max - y_min) * gh

    for tick in range(11, 18):
        tx = map_x(float(tick))
        parts.append(f'<line x1="{tx:.1f}" y1="{gy}" x2="{tx:.1f}" y2="{gy+gh}" stroke="#f1f5f9"/>')
        parts.append(f'<text x="{tx:.1f}" y="{gy+gh+14}" text-anchor="middle" font-size="9" fill="#4b5563">{tick}</text>')
    for tick in [6, 8, 10, 12]:
        ty = map_y(float(tick))
        parts.append(f'<line x1="{gx}" y1="{ty:.1f}" x2="{gx+gw}" y2="{ty:.1f}" stroke="#f1f5f9"/>')
        parts.append(f'<text x="{gx-6}" y="{ty+3:.1f}" text-anchor="end" font-size="9" fill="#4b5563">2^{tick}</text>')
    parts.append(f'<text x="{gx+gw/2:.1f}" y="{gy+gh+30}" text-anchor="middle" font-size="10" fill="#374151">log2(mean N_hard)</text>')

    rho_pts = [(map_x(math.log2(d["mean_n"])), map_y(math.log2(d["rho_ops"]))) for d in agg]
    cos_pts = [(map_x(math.log2(d["mean_n"])), map_y(math.log2(d["coset_ops"]))) for d in agg]
    parts.append(f'<polyline fill="none" stroke="#2563eb" stroke-width="2.2" points="' + " ".join(f"{x:.1f},{y:.1f}" for x, y in rho_pts) + '"/>')
    parts.append(f'<polyline fill="none" stroke="#dc2626" stroke-width="2.2" points="' + " ".join(f"{x:.1f},{y:.1f}" for x, y in cos_pts) + '"/>')
    for x, y in rho_pts:
        parts.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.2" fill="#2563eb"/>')
    for x, y in cos_pts:
        parts.append(f'<rect x="{x-3:.1f}" y="{y-3:.1f}" width="6" height="6" fill="#dc2626"/>')
    parts.append(f'<line x1="{gx+10}" y1="{gy+16}" x2="{gx+28}" y2="{gy+16}" stroke="#dc2626" stroke-width="2.2"/>')
    parts.append(f'<text x="{gx+33}" y="{gy+19}" font-size="9.5" fill="#1f2937">Glued Coset Solver (alpha={summary["panel4_e2e"]["coset_alpha_ops"]:.3f})</text>')
    parts.append(f'<line x1="{gx+10}" y1="{gy+31}" x2="{gx+28}" y2="{gy+31}" stroke="#2563eb" stroke-width="2.2"/>')
    parts.append(f'<text x="{gx+33}" y="{gy+34}" font-size="9.5" fill="#1f2937">W=16 Pollard Rho (alpha={summary["panel4_e2e"]["rho_alpha_ops"]:.3f})</text>')

    # Panel D (bottom-right): Cost Overhead Ratio (Coset / Pollard Rho) Across Bit Sizes
    px4, py4, pw4, ph4 = 475, 294, 405, 240
    parts.append(f'<rect x="{px4}" y="{py4}" width="{pw4}" height="{ph4}" rx="6" fill="#f9fafb" stroke="#d1d5db"/>')
    parts.append(f'<text x="{px4+12}" y="{py4+20}" font-size="12" font-weight="bold" fill="#111827">D. Glued Coset Overhead vs W=16 Pollard Rho</text>')
    gx2, gy2, gw2, gh2 = px4 + 46, py4 + 38, 340, 155
    parts.append(f'<rect x="{gx2}" y="{gy2}" width="{gw2}" height="{gh2}" fill="#ffffff" stroke="#cbd5e1"/>')
    r_max = 15.0
    map_ry = lambda v: gy2 + gh2 - (v / r_max) * gh2
    for v in [1, 5, 10, 15]:
        ty = map_ry(float(v))
        stroke = "#16a34a" if v == 1 else "#f1f5f9"
        dash = ' stroke-dasharray="4,3"' if v == 1 else ""
        parts.append(f'<line x1="{gx2}" y1="{ty:.1f}" x2="{gx2+gw2}" y2="{ty:.1f}" stroke="{stroke}"{dash}/>')
        parts.append(f'<text x="{gx2-6}" y="{ty+3:.1f}" text-anchor="end" font-size="9" fill="#4b5563">{v}x</text>')
    slot = gw2 / len(agg)
    for i, d in enumerate(agg):
        cx = gx2 + (i + 0.5) * slot
        r_ops = d["coset_ops"] / d["rho_ops"]
        r_fm = d["coset_fmuls"] / d["rho_fmuls"]
        r_wall = d["coset_us"] / d["rho_us"]
        for off, val, col in [(-11, r_ops, "#f59e0b"), (-2, r_fm, "#dc2626"), (7, r_wall, "#7c3aed")]:
            y_top = map_ry(min(val, r_max))
            h_bar = gy2 + gh2 - y_top
            parts.append(f'<rect x="{cx+off:.1f}" y="{y_top:.1f}" width="8" height="{h_bar:.1f}" fill="{col}"/>')
        parts.append(f'<text x="{cx:.1f}" y="{gy2+gh2+14}" text-anchor="middle" font-size="9" fill="#4b5563">{d["bits"]}b</text>')
    parts.append(f'<rect x="{gx2+10}" y="{gy2+8}" width="8" height="8" fill="#f59e0b"/><text x="{gx2+22}" y="{gy2+15}" font-size="9" fill="#1f2937">Ops ({summary["panel4_e2e"]["ops_ratio_coset_over_rho"]:.2f}x)</text>')
    parts.append(f'<rect x="{gx2+108}" y="{gy2+8}" width="8" height="8" fill="#dc2626"/><text x="{gx2+120}" y="{gy2+15}" font-size="9" fill="#1f2937">Fmuls ({summary["panel4_e2e"]["fmuls_ratio_coset_over_rho"]:.2f}x)</text>')
    parts.append(f'<rect x="{gx2+215}" y="{gy2+8}" width="8" height="8" fill="#7c3aed"/><text x="{gx2+227}" y="{gy2+15}" font-size="9" fill="#1f2937">Wall ({summary["panel4_e2e"]["wall_ratio_coset_over_rho"]:.2f}x)</text>')
    parts.append(f'<text x="{gx2+gw2/2:.1f}" y="{gy2+gh2+30}" text-anchor="middle" font-size="10" fill="#374151">Prime Field Bit Size (green line = 1.0x parity)</text>')

    parts.append("</svg>")
    return "\n".join(parts) + "\n"


def pdf_escape(s: str) -> str:
    return s.replace("\\", "\\\\").replace("(", "\\(").replace(")", "\\)")


def render_pdf(summary: dict, agg: list[dict]) -> bytes:
    """Minimal self-contained vector PDF 1.4 (< 12 KiB) summarizing all 5 panels + scaling chart."""
    lines = []
    # Title banner (Letter 612 x 792 pt)
    lines.append("0.07 0.10 0.16 rg 36 720 540 44 re f")
    lines.append("1 1 1 rg BT /F2 13 Tf 48 746 Td (Wave 49C: Hard-to-Weak Split-Jacobian \\(2,2\\) Gluing on Prime-Field E\\(F_p\\)) Tj ET")
    lines.append("0.82 0.86 0.92 rg BT /F1 9 Tf 48 730 Td (Study PRIME-HARD-WEAK-GLUING-20261225 | EXP-HARD-WEAK-GLUING-001 | All empirical counts [pcc:unverified]) Tj ET")

    # Section 1: Summary Table
    y = 700
    lines.append("0.07 0.10 0.16 rg BT /F2 11 Tf 36 700 Td (1. Headline Empirical & Formal Audit Summary [pcc:unverified]) Tj ET")
    y -= 16
    p1, p2, p3, p4c, p4e = (
        summary["panel1"], summary["panel2"], summary["panel3"],
        summary["panel4_conservation"], summary["panel4_e2e"],
    )
    table_rows = [
        ("Panel 1 (Gluing)", f"{p1['total_pairs']} smooth genus-2 curves (14 SS k=2, 14 Anom); {p1['hom_pass']}/{p1['hom_trials']} Phi hom & Phi_hat exact; {p1['anom_rational_2torsion_obstruction_confirmed']}/14 2-torsion block"),
        ("Panel 2 (p-adic Log)", f"Aux control: {p2['aux_1query_recoveries']}/{p2['total_samples']} 1-query DLP; Hard ell_2=0: {p2['hard_ell2_zero_count']}/{p2['total_samples']}; Max MI={p2['max_linear_combo_mi_bits']:.6f} bits"),
        ("Panel 3 (Tate Pairing)", f"Aux MOV control: {p3['mov_control_recoveries']}/{p3['total_samples']}; Hard e_ell==1: {p3['hard_annihilation_exact']}/{p3['total_samples']}; 2-torsion on G: {p3['shared_2torsion_trivial']}/{p3['shared_2torsion_total']}"),
        ("Panel 4A (Coset Cons.)", f"{p4c['total_smooth_divisors']:,} smooth divisors; 0 violations; Anom ratio={p4c['anom_hit_rate_ratio']:.3f} ({p4c['anom_free_r_aux_hits']}/{p4c['anom_direct_hits']}); SS ratio={p4c['ss_hit_rate_ratio']:.3f} ({p4c['ss_free_r_aux_hits']}/{p4c['ss_direct_hits']})"),
        ("Panel 4B (E2E 12..18b)", f"{p4e['total_solves']}/{p4e['total_solves']} verified; Coset/Rho: {p4e['ops_ratio_coset_over_rho']:.2f}x ops, {p4e['fmuls_ratio_coset_over_rho']:.2f}x fmuls, {p4e['wall_ratio_coset_over_rho']:.2f}x wall; alpha={p4e['coset_alpha_ops']:.3f} vs {p4e['rho_alpha_ops']:.3f}"),
        ("Panel 5 (Lean 4.34.1)", "HardWeakGluing.lean: 65 theorems, 0 sorry, 0 external deps, axioms=[propext, Quot.sound] only"),
    ]
    for label, val in table_rows:
        lines.append(f"0.96 0.97 0.98 rg 36 {y-4} 540 16 re f")
        lines.append(f"0.12 0.16 0.23 rg BT /F2 8.5 Tf 42 {y} Td ({pdf_escape(label)}) Tj ET")
        lines.append(f"0.22 0.25 0.32 rg BT /F1 8.5 Tf 155 {y} Td ({pdf_escape(val)}) Tj ET")
        y -= 19

    # Section 2: Vector Log-Log Scaling Plot
    y_plot_title = y - 14
    lines.append(f"0.07 0.10 0.16 rg BT /F2 11 Tf 36 {y_plot_title} Td (2. Matched E2E Scaling: Glued Free-R_aux Coset Solver vs W=16 Pollard Rho [pcc:unverified]) Tj ET")
    gx, gy, gw, gh = 78, y_plot_title - 185, 480, 165
    lines.append(f"0.98 0.99 1.0 rg {gx} {gy} {gw} {gh} re f 0.75 0.80 0.86 RG 0.8 w {gx} {gy} {gw} {gh} re S")
    x_min, x_max = 10.5, 17.0
    y_min, y_max = 6.0, 13.0
    mx = lambda lx: gx + (lx - x_min) / (x_max - x_min) * gw
    my = lambda ly: gy + (ly - y_min) / (y_max - y_min) * gh

    for tick in range(11, 18):
        tx = mx(float(tick))
        lines.append(f"0.90 0.92 0.95 RG 0.5 w {tx:.1f} {gy} m {tx:.1f} {gy+gh} l S")
        lines.append(f"0.30 0.35 0.42 rg BT /F1 8 Tf {tx-6:.1f} {gy-11} Td ({tick}) Tj ET")
    for tick in [6, 8, 10, 12]:
        ty = my(float(tick))
        lines.append(f"0.90 0.92 0.95 RG 0.5 w {gx} {ty:.1f} m {gx+gw} {ty:.1f} l S")
        lines.append(f"0.30 0.35 0.42 rg BT /F1 8 Tf {gx-24} {ty-3:.1f} Td (2^{tick}) Tj ET")
    lines.append(f"0.22 0.25 0.32 rg BT /F1 8.5 Tf {gx+gw/2-40:.1f} {gy-24} Td (log2\\(mean N_hard\\)) Tj ET")

    # Plot curves
    rho_pts = [(mx(math.log2(d["mean_n"])), my(math.log2(d["rho_ops"]))) for d in agg]
    cos_pts = [(mx(math.log2(d["mean_n"])), my(math.log2(d["coset_ops"]))) for d in agg]
    lines.append("0.15 0.39 0.92 RG 1.8 w " + f"{rho_pts[0][0]:.1f} {rho_pts[0][1]:.1f} m " + " ".join(f"{x:.1f} {y:.1f} l" for x, y in rho_pts[1:]) + " S")
    lines.append("0.86 0.15 0.15 RG 1.8 w " + f"{cos_pts[0][0]:.1f} {cos_pts[0][1]:.1f} m " + " ".join(f"{x:.1f} {y:.1f} l" for x, y in cos_pts[1:]) + " S")
    for x, ypt in rho_pts:
        lines.append(f"0.15 0.39 0.92 rg {x-2.5:.1f} {ypt-2.5:.1f} 5 5 re f")
    for x, ypt in cos_pts:
        lines.append(f"0.86 0.15 0.15 rg {x-2.5:.1f} {ypt-2.5:.1f} 5 5 re f")
    lines.append(f"0.86 0.15 0.15 rg BT /F2 8.5 Tf {gx+12} {gy+gh-16} Td (Red: Glued Coset Solver \\(alpha_ops={p4e['coset_alpha_ops']:.4f}, ops30={p4e['coset_ops30']:.1f}\\)) Tj ET")
    lines.append(f"0.15 0.39 0.92 rg BT /F2 8.5 Tf {gx+12} {gy+gh-30} Td (Blue: W=16 Pollard Rho \\(alpha_ops={p4e['rho_alpha_ops']:.4f}, ops30={p4e['rho_ops30']:.1f}\\)) Tj ET")

    # Section 3: Per-Bit E2E Table
    yt = gy - 44
    lines.append(f"0.07 0.10 0.16 rg BT /F2 11 Tf 36 {yt} Td (3. Per-Bit-Size E2E Comparison \\(32 Solves/Bit, 100% Verified\\) [pcc:unverified]) Tj ET")
    yt -= 16
    hdr = f"{'Bits':>4}  {'Mean N':>9}  {'Rho Ops':>8}  {'Coset Ops':>9}  {'Ops X':>6}  {'Rho Fmuls':>10}  {'Coset Fmuls':>11}  {'Fmul X':>7}  {'Wall X':>6}"
    lines.append(f"0.12 0.16 0.23 rg BT /F3 8.2 Tf 40 {yt} Td ({pdf_escape(hdr)}) Tj ET")
    yt -= 13
    for d in agg:
        row = (
            f"{d['bits']:>4}  {d['mean_n']:>9.1f}  {d['rho_ops']:>8.1f}  {d['coset_ops']:>9.1f}  "
            f"{d['coset_ops']/d['rho_ops']:>5.2f}x  {d['rho_fmuls']:>10.1f}  {d['coset_fmuls']:>11.1f}  "
            f"{d['coset_fmuls']/d['rho_fmuls']:>6.2f}x  {d['coset_us']/d['rho_us']:>5.2f}x"
        )
        lines.append(f"0.22 0.25 0.32 rg BT /F3 8.2 Tf 40 {yt} Td ({pdf_escape(row)}) Tj ET")
        yt -= 13

    # Conclusion footer
    yt -= 12
    lines.append(f"0.07 0.10 0.16 rg BT /F2 10 Tf 36 {yt} Td (Verdict: Hard-to-Weak Split-Jacobian Transfer Refuted Across All 3 Channels [pcc:unverified]) Tj ET")
    lines.append(f"0.25 0.30 0.38 rg BT /F1 8.5 Tf 36 {yt-14} Td (Coprime torsion order, differential orthogonality, and exact coset conservation block all leakage into E_hard.) Tj ET")
    lines.append(f"0.25 0.30 0.38 rg BT /F1 8.5 Tf 36 {yt-26} Td (Wall time: {summary['total_wall_s']:.2f} s on clean Commit 2 tree; claim ceiling: toy 12..18b + exact Lean 4 algebra.) Tj ET")

    stream = "\n".join(lines).encode("latin-1")
    zstream = zlib.compress(stream, 9)

    objs = [
        b"1 0 obj << /Type /Catalog /Pages 2 0 R >> endobj\n",
        b"2 0 obj << /Type /Pages /Kids [3 0 R] /Count 1 >> endobj\n",
        b"3 0 obj << /Type /Page /Parent 2 0 R /MediaBox [0 0 612 792] /Resources << /Font << /F1 4 0 R /F2 5 0 R /F3 6 0 R >> >> /Contents 7 0 R >> endobj\n",
        b"4 0 obj << /Type /Font /Subtype /Type1 /BaseFont /Helvetica >> endobj\n",
        b"5 0 obj << /Type /Font /Subtype /Type1 /BaseFont /Helvetica-Bold >> endobj\n",
        b"6 0 obj << /Type /Font /Subtype /Type1 /BaseFont /Courier >> endobj\n",
        f"7 0 obj << /Length {len(zstream)} /Filter /FlateDecode >>\nstream\n".encode("latin-1")
        + zstream
        + b"\nendstream\nendobj\n",
    ]
    out = bytearray(b"%PDF-1.4\n%\xe2\xe3\xcf\xd3\n")
    offsets = [0]
    for obj in objs:
        offsets.append(len(out))
        out.extend(obj)
    xref_pos = len(out)
    out.extend(f"xref\n0 {len(offsets)}\n0000000000 65535 f \n".encode("latin-1"))
    for off in offsets[1:]:
        out.extend(f"{off:010d} 00000 n \n".encode("latin-1"))
    out.extend(
        f"trailer << /Size {len(offsets)} /Root 1 0 R >>\nstartxref\n{xref_pos}\n%%EOF\n".encode("latin-1")
    )
    return bytes(out)


def main() -> None:
    summary, agg = load_data()
    svg = render_svg(summary, agg)
    svg_path = os.path.join(STUDY_DIR, "REPORT.svg")
    with open(svg_path, "w") as f:
        f.write(svg)
    pdf = render_pdf(summary, agg)
    pdf_path = os.path.join(STUDY_DIR, "REPORT.pdf")
    with open(pdf_path, "wb") as f:
        f.write(pdf)
    print(f"Wrote REPORT.svg ({len(svg)} bytes) and REPORT.pdf ({len(pdf)} bytes)")


if __name__ == "__main__":
    main()
