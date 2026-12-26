#!/usr/bin/env python3
"""Stdlib-only vector SVG + PDF report renderer for Wave 102C (EXP-PBSD-001)."""

import json
import math
import sys
from pathlib import Path


def esc(s: str) -> str:
    return (
        s.replace("&", "&amp;")
        .replace("<", "&lt;")
        .replace(">", "&gt;")
        .replace('"', "&quot;")
    )


def build_svg(res: dict) -> str:
    W, H = 980, 700
    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        '<rect width="100%" height="100%" fill="#0f172a"/>',
        '<style>',
        '  text { font-family: DejaVu Sans, Arial, sans-serif; fill: #e2e8f0; }',
        '  .title { font-size: 16px; font-weight: bold; fill: #f8fafc; }',
        '  .sub { font-size: 11px; fill: #94a3b8; }',
        '  .ptitle { font-size: 13px; font-weight: bold; fill: #38bdf8; }',
        '  .axis { stroke: #475569; stroke-width: 1.2; }',
        '  .grid { stroke: #1e293b; stroke-width: 1; }',
        '  .lbl { font-size: 10px; fill: #cbd5e1; }',
        '  .small { font-size: 9px; fill: #94a3b8; }',
        '</style>',
        '<text x="24" y="28" class="title">Wave 102C (EXP-PBSD-001): Modular Curves, Heegner Points, BSD Rank &amp; Canonical-Height Wall [pcc:unverified]</text>',
        '<text x="24" y="45" class="sub">Verdict: CLOSED_OBSTRUCTED | P1A 45/45 f_11==a_ell | P1B 168/168 tiny-k lift | P2 100% BSD rank 0&lt;1&lt;2 | P3A Omega(p^3) | P3B 0/28 broken | P4 112/112 rho | Lean4: 259 thms</text>',
    ]

    # Panel boxes: 2x2 grid
    boxes = [
        (24, 62, 456, 294),
        (500, 62, 456, 294),
        (24, 376, 456, 294),
        (500, 376, 456, 294),
    ]
    for bx, by, bw, bh in boxes:
        parts.append(
            f'<rect x="{bx}" y="{by}" width="{bw}" height="{bh}" rx="8" fill="#1e293b" stroke="#334155" stroke-width="1.2"/>'
        )

    # ------------------------------------------------------------------
    # Subplot A (top-left): Panel 2 BSD Mestre-Nagao Rank Separation
    # ------------------------------------------------------------------
    bx, by, bw, bh = boxes[0]
    parts.append(
        f'<text x="{bx+14}" y="{by+22}" class="ptitle">(A) Panel 2: BSD Mestre-Nagao S(E, 500) Rank Separation</text>'
    )
    curves = res["panel2_bsd_mestre_nagao"]["curves"]
    px0, py0, pw, ph = bx + 54, by + 44, bw - 74, bh - 86
    parts.append(f'<line x1="{px0}" y1="{py0+ph}" x2="{px0+pw}" y2="{py0+ph}" class="axis"/>')
    parts.append(f'<line x1="{px0}" y1="{py0}" x2="{px0}" y2="{py0+ph}" class="axis"/>')
    ymax = 16.0
    for ytick in [0, 4, 8, 12, 16]:
        yy = py0 + ph - (ytick / ymax) * ph
        parts.append(f'<line x1="{px0}" y1="{yy:.1f}" x2="{px0+pw}" y2="{yy:.1f}" class="grid"/>')
        parts.append(f'<text x="{px0-8}" y="{yy+3:.1f}" text-anchor="end" class="small">{ytick}</text>')
    colors_rank = {0: "#64748b", 1: "#38bdf8", 2: "#22c55e"}
    bar_w = pw / len(curves) * 0.62
    step_x = pw / len(curves)
    for idx, c in enumerate(curves):
        val = c["mestre_nagao_sum"]
        r = c["rank"]
        cx = px0 + (idx + 0.5) * step_x
        bar_h = (val / ymax) * ph
        yy = py0 + ph - bar_h
        col = colors_rank.get(r, "#f59e0b")
        parts.append(
            f'<rect x="{cx - bar_w/2:.1f}" y="{yy:.1f}" width="{bar_w:.1f}" height="{bar_h:.1f}" fill="{col}" rx="3"/>'
        )
        parts.append(
            f'<text x="{cx:.1f}" y="{yy-4:.1f}" text-anchor="middle" class="small">{val:.2f}</text>'
        )
        parts.append(
            f'<text x="{cx:.1f}" y="{py0+ph+14}" text-anchor="middle" class="lbl">{esc(c["label"])}</text>'
        )
        parts.append(
            f'<text x="{cx:.1f}" y="{py0+ph+26}" text-anchor="middle" class="small">r={r}</text>'
        )
    parts.append(
        f'<text x="{bx+14}" y="{by+bh-8}" class="small">Strict monotonic: r=0 (3.38..4.82) &lt; r=1 (8.58..9.75, +3.75) &lt; r=2 (14.45, +4.71)</text>'
    )

    # ------------------------------------------------------------------
    # Subplot B (top-right): Panel 3B Exact Quadratic Canonical Height h([k]P0)
    # ------------------------------------------------------------------
    bx, by, bw, bh = boxes[1]
    parts.append(
        f'<text x="{bx+14}" y="{by+22}" class="ptitle">(B) Panel 3B: Quadratic Height h(x([k]P_0)) = k^2 h_hat on 37a1</text>'
    )
    ht = res["panel3b_quadratic_height_wall"]["height_table"]
    px0, py0, pw, ph = bx + 54, by + 44, bw - 74, bh - 86
    parts.append(f'<line x1="{px0}" y1="{py0+ph}" x2="{px0+pw}" y2="{py0+ph}" class="axis"/>')
    parts.append(f'<line x1="{px0}" y1="{py0}" x2="{px0}" y2="{py0+ph}" class="axis"/>')
    xmax_k2, ymax_h = 400.0, 22.0
    for ytick in [0, 5, 10, 15, 20]:
        yy = py0 + ph - (ytick / ymax_h) * ph
        parts.append(f'<line x1="{px0}" y1="{yy:.1f}" x2="{px0+pw}" y2="{yy:.1f}" class="grid"/>')
        parts.append(f'<text x="{px0-8}" y="{yy+3:.1f}" text-anchor="end" class="small">{ytick}</text>')
    for xtick in [0, 100, 200, 300, 400]:
        xx = px0 + (xtick / xmax_k2) * pw
        parts.append(f'<text x="{xx:.1f}" y="{py0+ph+14}" text-anchor="middle" class="small">{xtick}</text>')
    # Theoretical line k^2 * h_hat
    h_hat = res["panel3b_quadratic_height_wall"]["theoretical_h_hat_37a1"]
    x_end = px0 + pw
    y_end = py0 + ph - ((400.0 * h_hat) / ymax_h) * ph
    parts.append(
        f'<line x1="{px0}" y1="{py0+ph}" x2="{x_end:.1f}" y2="{y_end:.1f}" stroke="#f59e0b" stroke-width="1.8" stroke-dasharray="5,3"/>'
    )
    # 18b EEA ceiling line ln(sqrt(2^18 / 2)) = 5.89
    y_ceil18 = py0 + ph - (5.89 / ymax_h) * ph
    parts.append(
        f'<line x1="{px0}" y1="{y_ceil18:.1f}" x2="{px0+pw}" y2="{y_ceil18:.1f}" stroke="#ef4444" stroke-width="1.2" stroke-dasharray="3,3"/>'
    )
    parts.append(
        f'<text x="{px0+pw-4}" y="{y_ceil18-4:.1f}" text-anchor="end" class="small" fill="#f87171">18b EEA ceiling (k&lt;=11)</text>'
    )
    pts_str = []
    for row in ht:
        xx = px0 + (row["k_sq"] / xmax_k2) * pw
        yy = py0 + ph - (row["h_naive"] / ymax_h) * ph
        pts_str.append(f"{xx:.1f},{yy:.1f}")
        parts.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="3.2" fill="#38bdf8"/>')
    parts.append(f'<polyline points="{" ".join(pts_str)}" fill="none" stroke="#38bdf8" stroke-width="1.5"/>')
    r2_20 = res["panel3b_quadratic_height_wall"]["height_fit_k1_20_r2"]
    parts.append(
        f'<text x="{bx+14}" y="{by+bh-8}" class="small">k^2 fit R^2={r2_20:.6f} (slope 0.0510 vs h_hat 0.0511) | Cold 37a1: 0/28 broken, AUC=0.499</text>'
    )

    # ------------------------------------------------------------------
    # Subplot C (bottom-left): Panel 3A/4 Omega(p^3) vs O(sqrt(N)) Scaling
    # ------------------------------------------------------------------
    bx, by, bw, bh = boxes[2]
    parts.append(
        f'<text x="{bx+14}" y="{by+22}" class="ptitle">(C) Panels 3A &amp; 4: X_0(M) Omega(p^3) Wall vs W=16 Pollard Rho</text>'
    )
    px0, py0, pw, ph = bx + 54, by + 44, bw - 74, bh - 86
    parts.append(f'<line x1="{px0}" y1="{py0+ph}" x2="{px0+pw}" y2="{py0+ph}" class="axis"/>')
    parts.append(f'<line x1="{px0}" y1="{py0}" x2="{px0}" y2="{py0+ph}" class="axis"/>')
    xmin_b, xmax_b = 11.5, 18.5
    ymin_l2, ymax_l2 = 4.0, 58.0
    for ytick in [10, 20, 30, 40, 50]:
        yy = py0 + ph - ((ytick - ymin_l2) / (ymax_l2 - ymin_l2)) * ph
        parts.append(f'<line x1="{px0}" y1="{yy:.1f}" x2="{px0+pw}" y2="{yy:.1f}" class="grid"/>')
        parts.append(f'<text x="{px0-8}" y="{yy+3:.1f}" text-anchor="end" class="small">2^{ytick}</text>')
    for b in [12, 13, 14, 15, 16, 17, 18]:
        xx = px0 + ((b - xmin_b) / (xmax_b - xmin_b)) * pw
        parts.append(f'<text x="{xx:.1f}" y="{py0+ph+14}" text-anchor="middle" class="small">{b}b</text>')
    p3a_curves = res["panel3a_cubic_conductor_wall"]["curves"]
    p4_curves = res["panel4_e2e_benchmark"]["per_curve"]
    for r3, r4 in zip(p3a_curves, p4_curves):
        l2p = math.log2(r3["p"])
        xx = px0 + ((l2p - xmin_b) / (xmax_b - xmin_b)) * pw
        yd = py0 + ph - ((r3["log2_abs_disc"] - ymin_l2) / (ymax_l2 - ymin_l2)) * ph
        yr = py0 + ph - ((r3["log2_rad_disc"] - ymin_l2) / (ymax_l2 - ymin_l2)) * ph
        yrho = py0 + ph - ((math.log2(r4["rho_mean_ops"]) - ymin_l2) / (ymax_l2 - ymin_l2)) * ph
        parts.append(f'<circle cx="{xx:.1f}" cy="{yd:.1f}" r="3.0" fill="#ef4444"/>')
        parts.append(f'<circle cx="{xx:.1f}" cy="{yr:.1f}" r="2.8" fill="#f59e0b"/>')
        parts.append(f'<circle cx="{xx:.1f}" cy="{yrho:.1f}" r="3.2" fill="#22c55e"/>')
    # Legend
    parts.append(f'<circle cx="{px0+12}" cy="{py0+12}" r="3.5" fill="#ef4444"/>')
    parts.append(f'<text x="{px0+20}" y="{py0+15}" class="small">|Delta| (mean 2.95*b)</text>')
    parts.append(f'<circle cx="{px0+136}" cy="{py0+12}" r="3.5" fill="#f59e0b"/>')
    parts.append(f'<text x="{px0+144}" y="{py0+15}" class="small">rad(|Delta|) (mean 2.48*b)</text>')
    parts.append(f'<circle cx="{px0+275}" cy="{py0+12}" r="3.5" fill="#22c55e"/>')
    parts.append(f'<text x="{px0+283}" y="{py0+15}" class="small">W=16 Rho (0.42*b)</text>')
    parts.append(
        f'<text x="{bx+14}" y="{by+bh-8}" class="small">At 18b: rad(|Delta|)/12 loses 1.38e10x (|Delta|/12 loses 6.01e12x) to W=16 Pollard rho</text>'
    )

    # ------------------------------------------------------------------
    # Subplot D (bottom-right): Panel 1B Tiny-k O(1) Lift vs Cold Rho & Wall Summary
    # ------------------------------------------------------------------
    bx, by, bw, bh = boxes[3]
    parts.append(
        f'<text x="{bx+14}" y="{by+22}" class="ptitle">(D) Panel 1B: Tiny-k O(1) Lift (37a1) vs Expected Pollard Rho</text>'
    )
    px0, py0, pw, ph = bx + 54, by + 44, bw - 74, bh - 86
    parts.append(f'<line x1="{px0}" y1="{py0+ph}" x2="{px0+pw}" y2="{py0+ph}" class="axis"/>')
    parts.append(f'<line x1="{px0}" y1="{py0}" x2="{px0}" y2="{py0+ph}" class="axis"/>')
    xmin_b, xmax_b = 11.5, 22.5
    ymin_o, ymax_o = 1.0, 12.0
    for ytick in [2, 4, 6, 8, 10, 12]:
        yy = py0 + ph - ((ytick - ymin_o) / (ymax_o - ymin_o)) * ph
        parts.append(f'<line x1="{px0}" y1="{yy:.1f}" x2="{px0+pw}" y2="{yy:.1f}" class="grid"/>')
        parts.append(f'<text x="{px0-8}" y="{yy+3:.1f}" text-anchor="end" class="small">2^{ytick}</text>')
    for b in [12, 14, 16, 18, 20, 22]:
        xx = px0 + ((b - xmin_b) / (xmax_b - xmin_b)) * pw
        parts.append(f'<text x="{xx:.1f}" y="{py0+ph+14}" text-anchor="middle" class="small">{b}b</text>')
    p1b_list = res["panel1b_tiny_k_lift_37a1"]["per_prime"]
    for row in p1b_list:
        l2p = math.log2(row["p"])
        xx = px0 + ((l2p - xmin_b) / (xmax_b - xmin_b)) * pw
        ylift = py0 + ph - ((math.log2(row["mean_ops"]) - ymin_o) / (ymax_o - ymin_o)) * ph
        rho_exp = math.sqrt(math.pi * row["n"] / 4.0)
        yrho = py0 + ph - ((math.log2(rho_exp) - ymin_o) / (ymax_o - ymin_o)) * ph
        parts.append(f'<circle cx="{xx:.1f}" cy="{ylift:.1f}" r="3.2" fill="#38bdf8"/>')
        parts.append(f'<circle cx="{xx:.1f}" cy="{yrho:.1f}" r="3.0" fill="#a855f7"/>')
    parts.append(f'<circle cx="{px0+12}" cy="{py0+12}" r="3.5" fill="#38bdf8"/>')
    parts.append(f'<text x="{px0+20}" y="{py0+15}" class="small">Tiny-k EEA Lift (168/168, OLS=-0.004)</text>')
    parts.append(f'<circle cx="{px0+215}" cy="{py0+12}" r="3.5" fill="#a855f7"/>')
    parts.append(f'<text x="{px0+223}" y="{py0+15}" class="small">sqrt(pi*N/4) Rho</text>')
    parts.append(
        f'<text x="{bx+14}" y="{by+bh-8}" class="small">22b tiny-k speedup: 228.6x | Cold uniform 37a1: 0/28 broken | secp256k1: 0 Z-points</text>'
    )

    parts.append("</svg>\n")
    return "\n".join(parts)


def build_pdf(res: dict) -> bytes:
    """Minimal self-contained single-page vector PDF (< 16 KiB) with Helvetica + vector plots."""
    p1a = res["panel1a_modularity_11a1"]
    p1b = res["panel1b_tiny_k_lift_37a1"]
    p2 = res["panel2_bsd_mestre_nagao"]
    p3a = res["panel3a_cubic_conductor_wall"]
    p3b = res["panel3b_quadratic_height_wall"]
    p4 = res["panel4_e2e_benchmark"]

    def pdf_esc(t: str) -> str:
        return t.replace("\\", "\\\\").replace("(", "\\(").replace(")", "\\)")

    cmds = []
    # Background
    cmds.append("0.98 0.99 1.0 rg 0 0 612 792 re f")
    # Header banner
    cmds.append("0.06 0.09 0.16 rg 0 726 612 66 re f")
    cmds.append("1 1 1 rg BT /F2 13 Tf 28 766 Td (Wave 102C \\(EXP-PBSD-001\\): Modular Curves, Heegner Points, BSD & Height Wall) Tj ET")
    cmds.append("0.75 0.85 0.95 rg BT /F1 8.5 Tf 28 748 Td (Verdict: CLOSED_OBSTRUCTED | 45/45 f_11 Modularity | 168/168 Tiny-k Lift | 100% BSD Rank | 0/28 Cold Broken | 259 Lean4 Thms [pcc:unverified]) Tj ET")
    cmds.append("0.65 0.75 0.85 rg BT /F1 8 Tf 28 735 Td (Campaign: PRIME-MODULAR-CURVES-HEEGNER-BSD-ANALYTIC-RANK-EC-20261225 | Clean-tree benchrec wall: 0.141s [pcc:unverified]) Tj ET")

    # Summary table box
    cmds.append("0.93 0.95 0.98 rg 28 548 556 164 re f")
    cmds.append("0.20 0.30 0.45 RG 0.8 w 28 548 556 164 re S")
    cmds.append("0.05 0.12 0.25 rg BT /F2 10 Tf 38 696 Td (Executive Panel Summary [pcc:unverified]) Tj ET")

    lines = [
        f"P1A Modularity X_0(11): {p1a['good_199_exact']}/{p1a['good_199_total']} good primes<=199, {p1a['odd_211_exact']}/{p1a['odd_211_total']} odd<=211, {p1a['hecke_exact']}/{p1a['hecke_checks']} Hecke, 0 Hasse-Weil err",
        f"P1B Tiny-k Lift (37a1): {p1b['instances_recovered']}/{p1b['instances_total']} exact (k=2..8, 12..22b), OLS={p1b['ols_slope_log2_ops_vs_log2_p']:.4f} (O(1)), 228.6x vs rho at 22b",
        f"P2  BSD Mestre-Nagao  : 7 Cremona curves strict monotonic r=0 ({p2['max_rank0']:.2f}) < r=1 ({p2['min_rank1']:.2f}..{p2['max_rank1']:.2f}) < r=2 ({p2['min_rank2']:.2f})",
        f"P3A Cubic Genus Wall  : 28 cold curves, mean log2|D|/log2(p)={p3a['mean_ratio_log2_disc_over_log2_p']:.3f} (med {p3a['median_ratio_log2_disc_over_log2_p']:.3f}), rad={p3a['mean_ratio_log2_rad_over_log2_p']:.3f}, 0/28 j-match",
        f"P3B Quad Height Wall  : 37a1 h(x) vs k^2 R^2={p3b['height_fit_k1_20_r2']:.6f}; 28k cold 37a1: 0/28 broken, 0 non-tiny, AUC_lsb={p3b['predictor_auc_lsb']:.4f}, MI={p3b['predictor_mi_bc_lsb_bits']:.6f}b",
        f"P4  E2E Head-to-Head  : W=16 Pollard rho {p4['rho_verified']}/{p4['targets_total']} (OLS={p4['rho_ols_slope']:.4f}, 896 B) vs 0/112 lift; X_0(M) loses 1.38e10x (rad) / 6.01e12x (|D|) at 18b",
        "P5  Core Lean 4 v4.34 : 259 constructive theorems, 0 sorry, [propext, Quot.sound] only, incl. Mordell secp256k1 y^2 != x^3 + 7",
    ]
    y = 678
    for ln in lines:
        cmds.append(f"0.10 0.14 0.22 rg BT /F1 8.2 Tf 38 {y} Td ({pdf_esc(ln)}) Tj ET")
        y -= 17

    # Chart 1 (left): Panel 2 Mestre-Nagao bars
    cx, cy, cw, ch = 28, 300, 268, 224
    cmds.append(f"1 1 1 rg {cx} {cy} {cw} {ch} re f")
    cmds.append(f"0.7 0.75 0.82 RG 0.8 w {cx} {cy} {cw} {ch} re S")
    cmds.append(f"0.05 0.25 0.50 rg BT /F2 9.5 Tf {cx+10} {cy+ch-18} Td (Panel 2: BSD Mestre-Nagao S(E, 500)) Tj ET")
    px, py, pw, ph = cx + 32, cy + 32, cw - 46, ch - 64
    cmds.append(f"0.3 0.35 0.45 RG 0.8 w {px} {py} m {px+pw} {py} l {px} {py} m {px} {py+ph} l S")
    curves = p2["curves"]
    step = pw / len(curves)
    bw = step * 0.58
    rcols = {0: "0.45 0.52 0.60", 1: "0.10 0.55 0.85", 2: "0.10 0.65 0.35"}
    for i, c in enumerate(curves):
        bh = (c["mestre_nagao_sum"] / 16.0) * ph
        bx = px + (i + 0.5) * step - bw / 2
        cmds.append(f"{rcols[c['rank']]} rg {bx:.1f} {py:.1f} {bw:.1f} {bh:.1f} re f")
        cmds.append(f"0.1 0.1 0.2 rg BT /F1 7 Tf {bx:.1f} {py-10:.1f} Td ({pdf_esc(c['label'])}) Tj ET")
        cmds.append(f"0.1 0.1 0.2 rg BT /F1 6.5 Tf {bx:.1f} {py+bh+3:.1f} Td ({c['mestre_nagao_sum']:.1f}) Tj ET")

    # Chart 2 (right): Panel 3B Quadratic Canonical Height h([k]P0) vs k^2
    cx, cy, cw, ch = 316, 300, 268, 224
    cmds.append(f"1 1 1 rg {cx} {cy} {cw} {ch} re f")
    cmds.append(f"0.7 0.75 0.82 RG 0.8 w {cx} {cy} {cw} {ch} re S")
    cmds.append(f"0.05 0.25 0.50 rg BT /F2 9.5 Tf {cx+10} {cy+ch-18} Td (Panel 3B: Quadratic Height h(x) vs k^2) Tj ET")
    px, py, pw, ph = cx + 32, cy + 32, cw - 46, ch - 64
    cmds.append(f"0.3 0.35 0.45 RG 0.8 w {px} {py} m {px+pw} {py} l {px} {py} m {px} {py+ph} l S")
    ht = p3b["height_table"]
    cmds.append("0.10 0.50 0.85 RG 1.4 w")
    for idx, row in enumerate(ht):
        xx = px + (row["k_sq"] / 400.0) * pw
        yy = py + (row["h_naive"] / 22.0) * ph
        cmds.append(f"{xx:.1f} {yy:.1f} {'m' if idx == 0 else 'l'}")
    cmds.append("S")
    y_c = py + (5.89 / 22.0) * ph
    cmds.append(f"0.85 0.20 0.20 RG 0.9 w {px:.1f} {y_c:.1f} m {px+pw:.1f} {y_c:.1f} l S")
    cmds.append(f"0.75 0.15 0.15 rg BT /F1 7 Tf {px+pw-88:.1f} {y_c+4:.1f} Td (18b EEA ceiling) Tj ET")
    cmds.append(f"0.1 0.1 0.2 rg BT /F1 7.5 Tf {px} {py-14:.1f} Td (k^2 in [1..400], R^2 = {p3b['height_fit_k1_20_r2']:.6f}) Tj ET")

    # Chart 3 (bottom full-width): Panel 3A & 4 Omega(p^3) vs Pollard rho
    cx, cy, cw, ch = 28, 48, 556, 232
    cmds.append(f"1 1 1 rg {cx} {cy} {cw} {ch} re f")
    cmds.append(f"0.7 0.75 0.82 RG 0.8 w {cx} {cy} {cw} {ch} re S")
    cmds.append(f"0.05 0.25 0.50 rg BT /F2 9.5 Tf {cx+10} {cy+ch-18} Td (Panels 3A & 4: Cubic Discriminant/Conductor Wall Omega(p^3) vs W=16 Pollard Rho O(sqrt(N))) Tj ET")
    px, py, pw, ph = cx + 44, cy + 32, cw - 68, ch - 64
    cmds.append(f"0.3 0.35 0.45 RG 0.8 w {px} {py} m {px+pw} {py} l {px} {py} m {px} {py+ph} l S")
    for b in [12, 13, 14, 15, 16, 17, 18]:
        xx = px + ((b - 11.5) / 7.0) * pw
        cmds.append(f"0.1 0.1 0.2 rg BT /F1 7.5 Tf {xx-6:.1f} {py-12:.1f} Td ({b}b) Tj ET")
    for yt in [10, 20, 30, 40, 50]:
        yy = py + ((yt - 4.0) / 54.0) * ph
        cmds.append(f"0.1 0.1 0.2 rg BT /F1 7 Tf {px-26:.1f} {yy-2:.1f} Td (2^{yt}) Tj ET")
    for r3, r4 in zip(p3a["curves"], p4["per_curve"]):
        xx = px + ((math.log2(r3["p"]) - 11.5) / 7.0) * pw
        yd = py + ((r3["log2_abs_disc"] - 4.0) / 54.0) * ph
        yr = py + ((r3["log2_rad_disc"] - 4.0) / 54.0) * ph
        yrho = py + ((math.log2(r4["rho_mean_ops"]) - 4.0) / 54.0) * ph
        cmds.append(f"0.85 0.15 0.15 rg {xx-2:.1f} {yd-2:.1f} 4 4 re f")
        cmds.append(f"0.90 0.55 0.05 rg {xx-1.8:.1f} {yr-1.8:.1f} 3.6 3.6 re f")
        cmds.append(f"0.10 0.65 0.30 rg {xx-2:.1f} {yrho-2:.1f} 4 4 re f")
    cmds.append(f"0.85 0.15 0.15 rg BT /F2 8 Tf {px+10} {py+ph-12} Td (Red: log2|Delta| mean 2.95*b) Tj ET")
    cmds.append(f"0.80 0.45 0.00 rg BT /F2 8 Tf {px+165} {py+ph-12} Td (Amber: log2 rad|Delta| mean 2.48*b) Tj ET")
    cmds.append(f"0.10 0.55 0.25 rg BT /F2 8 Tf {px+345} {py+ph-12} Td (Green: W=16 Rho 112/112, OLS=0.421) Tj ET")
    cmds.append(f"0.2 0.25 0.35 rg BT /F1 7.5 Tf {cx+10} {cy+8} Td (secp256k1: generic lift 3*256 = 768b vs 128b rho [+640b gap]; Mordell theorem: 0 integer points on y^2 = x^3 + 7 [pcc:unverified]) Tj ET")

    stream = "\n".join(cmds).encode("latin-1")

    objs = []
    objs.append(b"1 0 obj\n<< /Type /Catalog /Pages 2 0 R >>\nendobj\n")
    objs.append(b"2 0 obj\n<< /Type /Pages /Kids [3 0 R] /Count 1 >>\nendobj\n")
    objs.append(
        b"3 0 obj\n<< /Type /Page /Parent 2 0 R /MediaBox [0 0 612 792] "
        b"/Resources << /Font << /F1 4 0 R /F2 5 0 R >> >> /Contents 6 0 R >>\nendobj\n"
    )
    objs.append(b"4 0 obj\n<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica >>\nendobj\n")
    objs.append(b"5 0 obj\n<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica-Bold >>\nendobj\n")
    objs.append(
        f"6 0 obj\n<< /Length {len(stream)} >>\nstream\n".encode("latin-1")
        + stream
        + b"\nendstream\nendobj\n"
    )

    out = bytearray(b"%PDF-1.4\n")
    offsets = []
    for o in objs:
        offsets.append(len(out))
        out.extend(o)
    xref_pos = len(out)
    out.extend(f"xref\n0 {len(objs)+1}\n0000000000 65535 f \n".encode("latin-1"))
    for off in offsets:
        out.extend(f"{off:010d} 00000 n \n".encode("latin-1"))
    out.extend(
        f"trailer\n<< /Size {len(objs)+1} /Root 1 0 R >>\nstartxref\n{xref_pos}\n%%EOF\n".encode(
            "latin-1"
        )
    )
    return bytes(out)


def main() -> None:
    study_dir = Path(__file__).resolve().parent
    repo_root = study_dir.parent.parent
    res_path = (
        repo_root
        / "benchmarks"
        / "20261225-prime-modular-curves-heegner-bsd-height-ec"
        / "results.json"
    )
    res = json.loads(res_path.read_text())
    svg_text = build_svg(res)
    pdf_bytes = build_pdf(res)
    (study_dir / "REPORT.svg").write_text(svg_text)
    (study_dir / "REPORT.pdf").write_bytes(pdf_bytes)
    print(f"Wrote REPORT.svg ({len(svg_text)} B) and REPORT.pdf ({len(pdf_bytes)} B)")


if __name__ == "__main__":
    main()
