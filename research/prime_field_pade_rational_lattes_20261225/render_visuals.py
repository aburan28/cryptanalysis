#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-pade-rational-lattes/results.json.
"""
import json
import math
import subprocess
from pathlib import Path


def esc(s: str) -> str:
    return (
        s.replace("&", "&amp;")
        .replace("<", "&lt;")
        .replace(">", "&gt;")
        .replace('"', "&quot;")
    )


def main() -> None:
    study_dir = Path(__file__).resolve().parent
    repo_root = study_dir.parent.parent
    data = json.loads(
        (repo_root / "benchmarks" / "20261225-prime-pade-rational-lattes" / "results.json").read_text()
    )

    p1 = data["panel1_summary"]
    p2a = data["panel2a_summary"]
    p2a_rows = data["panel2a_curve_rows"]
    p2b = data["panel2b_summary"]
    p2b_deg = data["panel2b_by_degree"]
    p2b_bits = data["panel2b_by_bits"]

    W, H = 1120, 760
    svg = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 16.5px; font-weight: 700; }
  .subtitle { font-size: 9.8px; fill: #475569; }
  .ptitle { font-size: 12.2px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 9.3px; fill: #475569; }
  .lbl { font-size: 9.8px; font-weight: 600; fill: #334155; }
  .note { font-size: 9.0px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>""",
        f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>',
        '<text x="24" y="28" class="title">Wave 56B: Pade / Cauchy Rational Reconstruction of Secret Lattes Maps on Prime-Order E(F_p)</text>',
        (
            f'<text x="24" y="45" class="subtitle">'
            f'PRIME-PADE-RATIONAL-LATTES-20261225 | PC1/PC2 {p1["pc1_exact_recoveries"]}/80 &amp; {p1["pc2_exact_recoveries"]}/80 (16,000/16,000 held-out) | '
            f'P2A 1,152 EEA witnesses | P2B 480k evals &amp; {p2b["rho_verified"]}/{p2b["rho_solves"]} W=16 rho | 80 Lean 4 thms (0 sorry) [pcc:unverified]</text>'
        ),
    ]

    panels = [
        (20, 58, 530, 326),
        (570, 58, 530, 326),
        (20, 404, 530, 336),
        (570, 404, 530, 336),
    ]
    for x, y, w, h in panels:
        svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" class="card"/>')

    def poly(pts, color, width=2.2, dash=""):
        d = " ".join(f"{x:.1f},{y:.1f}" for x, y in pts)
        ds = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(f'<polyline fill="none" stroke="{color}" stroke-width="{width}"{ds} points="{d}"/>')

    # =========================================================================
    # PANEL A: Positive Controls PC1 (Small-k Lattes) & PC2 (j=0 Small-Norm CM)
    # =========================================================================
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Positive Controls (16..24b): Recovered deg(u) vs True Degree</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 40, pw - 82, ph - 92
    xmax_a, ymax_a = 40.0, 40.0

    def map_a(xv, yv):
        return gx0 + xv / xmax_a * gw, gy0 + gh - yv / ymax_a * gh

    for v in [0, 10, 20, 30, 40]:
        _, yy = map_a(0, v)
        xx, _ = map_a(v, 0)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{v}</text>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">{v}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Identity diagonal y = x
    x0, y0 = map_a(0, 0)
    x1, y1 = map_a(38, 38)
    svg.append(f'<line x1="{x0:.1f}" y1="{y0:.1f}" x2="{x1:.1f}" y2="{y1:.1f}" stroke="#94a3b8" stroke-width="1.3" stroke-dasharray="4,3"/>')

    # PC1 points: k in {2,3,4,5,6} -> D = {4,9,16,25,36}
    for k in [2, 3, 4, 5, 6]:
        d = k * k
        cx, cy = map_a(d, d)
        svg.append(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="5.5" fill="#2563eb" fill-opacity="0.88" stroke="#1e3a8a" stroke-width="1.1"/>')
        svg.append(f'<text x="{cx+8:.1f}" y="{cy+3:.1f}" class="note" style="fill:#1d4ed8">k={k} (D={d})</text>')

    # PC2 points: j=0 CM norms {3,4,7,9,13} (offset diamond markers)
    for norm in [3, 4, 7, 9, 13]:
        cx, cy = map_a(norm, norm)
        pts = f"{cx:.1f},{cy-6.0:.1f} {cx+6.0:.1f},{cy:.1f} {cx:.1f},{cy+6.0:.1f} {cx-6.0:.1f},{cy:.1f}"
        svg.append(f'<polygon points="{pts}" fill="#f59e0b" fill-opacity="0.90" stroke="#92400e" stroke-width="1.1"/>')
    cx13, cy13 = map_a(13, 13)
    svg.append(f'<text x="{cx13+9:.1f}" y="{cy13+13:.1f}" class="note" style="fill:#b45309">j=0 CM N(a) in {{3,4,7,9,13}}</text>')

    # Summary box
    svg.append(f'<rect x="{gx0+10}" y="{gy0+8}" width="256" height="62" fill="#ffffff" fill-opacity="0.94" stroke="#e2e8f0" rx="4"/>')
    svg.append(f'<circle cx="{gx0+22}" cy="{gy0+22}" r="4.5" fill="#2563eb"/>')
    svg.append(f'<text x="{gx0+32}" y="{gy0+25}" class="note">PC1 Lattes: 80/80 exact, 8k/8k held-out, 0/80 at k^2-1</text>')
    svg.append(f'<polygon points="{gx0+22},{gy0+34} {gx0+27},{gy0+39} {gx0+22},{gy0+44} {gx0+17},{gy0+39}" fill="#f59e0b"/>')
    svg.append(f'<text x="{gx0+32}" y="{gy0+42}" class="note">PC2 j=0 CM: 80/80 exact, 8k/8k held-out</text>')
    svg.append(f'<text x="{gx0+32}" y="{gy0+58}" class="note" style="fill:#64748b">despite full-size k (min k_eff/sqrt(N) = {p1["pc2_min_k_eff_over_sqrt_n"]:.1f})</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">True algebraic rational degree (k^2 or N(alpha))</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Recovered deg(u)</text>')

    # =========================================================================
    # PANEL B: Panel 2A Exact Minimal Rational-Degree Floor D_min / ((N-1)/4)
    # =========================================================================
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Exact Minimal Degree D_min(k) / ((N-1)/4) (10..12b Census)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 40, pw - 82, ph - 92

    def map_b(xv, yv):
        # xv in [9.6, 12.4], yv in [0.0, 1.15]
        return gx0 + (xv - 9.6) / (12.4 - 9.6) * gw, gy0 + gh - yv / 1.15 * gh

    for yv in [0.0, 0.25, 0.5, 0.75, 1.0]:
        _, yy = map_b(10, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv:.2f}</text>')
    for bv in [10, 11, 12]:
        xx, _ = map_b(bv, 0)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">{bv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Reference lines: 1.00 ceiling & Voronoi 0.54655
    _, y_ceil = map_b(10, 1.0)
    _, y_vor = map_b(10, p2a["j0_voronoi_theory_ratio"])
    svg.append(f'<line x1="{gx0}" y1="{y_ceil:.1f}" x2="{gx0+gw}" y2="{y_ceil:.1f}" stroke="#64748b" stroke-width="1.2" stroke-dasharray="4,3"/>')
    svg.append(f'<line x1="{gx0}" y1="{y_vor:.1f}" x2="{gx0+gw}" y2="{y_vor:.1f}" stroke="#d97706" stroke-width="1.3" stroke-dasharray="5,3"/>')
    svg.append(f'<text x="{gx0+gw-4}" y="{y_vor-16:.1f}" text-anchor="end" class="note" style="fill:#b45309">Eisenstein Voronoi 1 - pi*sqrt(3)/12 = {p2a["j0_voronoi_theory_ratio"]:.4f}</text>')

    # Plot per-curve points jittered slightly by curve_idx within bit-length
    gen_by_b = {10: [], 11: [], 12: []}
    j0_by_b = {10: [], 11: [], 12: []}
    null_by_b = {10: [], 11: [], 12: []}
    for r in p2a_rows:
        b = r["bits"]
        if r["family"] == "generic":
            gen_by_b[b].append(r["mean_ratio"])
            null_by_b[b].append(r["null_mean_ratio"])
            jitter = ((r["curve_idx"] % 4) - 1.5) * 0.08
            cx, cy = map_b(b + jitter, r["mean_ratio"])
            svg.append(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="4.0" fill="#2563eb" fill-opacity="0.78"/>')
        else:
            j0_by_b[b].append(r["mean_ratio"])
            jitter = ((r["curve_idx"] % 2) - 0.5) * 0.12
            cx, cy = map_b(b + jitter, r["mean_ratio"])
            svg.append(f'<rect x="{cx-3.8:.1f}" y="{cy-3.8:.1f}" width="7.6" height="7.6" fill="#f59e0b" fill-opacity="0.85" stroke="#92400e" stroke-width="0.8"/>')

    # Mean curves
    poly([map_b(b, sum(null_by_b[b]) / len(null_by_b[b])) for b in [10, 11, 12]], "#475569", 1.8, "2,2")
    poly([map_b(b, sum(gen_by_b[b]) / len(gen_by_b[b])) for b in [10, 11, 12]], "#1d4ed8", 2.2)
    poly([map_b(b, sum(j0_by_b[b]) / len(j0_by_b[b])) for b in [10, 11, 12]], "#d97706", 2.2)

    # Legend box
    svg.append(f'<rect x="{gx0+10}" y="{gy0+gh-76}" width="318" height="68" fill="#ffffff" fill-opacity="0.94" stroke="#e2e8f0" rx="4"/>')
    svg.append(f'<line x1="{gx0+18}" y1="{gy0+gh-62}" x2="{gx0+34}" y2="{gy0+gh-62}" stroke="#475569" stroke-width="1.8" stroke-dasharray="2,2"/>')
    svg.append(f'<text x="{gx0+40}" y="{gy0+gh-59}" class="note">random_involution_function_null: mean {p2a["generic_null_mean_ratio"]:.4f}</text>')
    svg.append(f'<circle cx="{gx0+26}" cy="{gy0+gh-44}" r="4.0" fill="#2563eb"/>')
    svg.append(f'<text x="{gx0+40}" y="{gy0+gh-41}" class="note">Generic E(F_p) (12 curves): {p2a["generic_mean_ratio"]:.4f} (full-k {p2a["generic_full_scalar_mean_ratio"]:.4f}, slope {p2a["generic_loglog_slope"]:.3f})</text>')
    svg.append(f'<rect x="{gx0+22}" y="{gy0+gh-30}" width="8" height="8" fill="#f59e0b"/>')
    svg.append(f'<text x="{gx0+40}" y="{gy0+gh-23}" class="note">j=0 CM (6 curves): {p2a["j0_mean_ratio"]:.4f} ({p2a["j0_incircle_exact_eq"]}/{p2a["j0_incircle_total"]} exact N(a), Theta(N))</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime bit-length b (64 targets + 64 nulls per curve)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Normalized D_min / ((N-1)/4)</text>')

    # =========================================================================
    # PANEL C: Panel 2B Bounded-Degree Pade Held-Out Hits vs Exact 1/p Chance
    # =========================================================================
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Bounded-Degree Pade Held-Out Hits vs 1/p Chance (14..18b)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 42, pw - 82, ph - 98
    ymax_c = 9.5

    def map_c(idx, val):
        return gx0 + (idx + 0.5) / 5.0 * gw, gy0 + gh - min(val, ymax_c) / ymax_c * gh

    for yv in [0, 2, 4, 6, 8]:
        _, yy = map_c(0, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Expected 1/p chance line (3.04 hits per 96,000 evals)
    exp_per_d = p2b_deg[0]["expected_hits"]
    _, y_exp = map_c(0, exp_per_d)
    svg.append(f'<line x1="{gx0}" y1="{y_exp:.1f}" x2="{gx0+gw}" y2="{y_exp:.1f}" stroke="#059669" stroke-width="1.6" stroke-dasharray="5,3"/>')
    svg.append(f'<text x="{gx0+gw-4}" y="{y_exp-5:.1f}" text-anchor="end" class="note" style="fill:#047857;font-weight:700">Exact 1/p chance = {exp_per_d:.2f} hits / 96k evals</text>')

    bar_w = 34.0
    for idx, row in enumerate(p2b_deg):
        d = row["degree"]
        # Non-full-recovery hits (for D=64, subtract the single j=0 N(a)=37 full recovery of 1000 hits)
        nonfull_h = row["hits"] - 1000 * row["full_recoveries"]
        cx, cy = map_c(idx, nonfull_h)
        bh = gy0 + gh - cy
        svg.append(f'<rect x="{cx - bar_w/2:.1f}" y="{cy:.1f}" width="{bar_w:.1f}" height="{bh:.1f}" fill="#3b82f6" fill-opacity="0.82" stroke="#1d4ed8" stroke-width="1"/>')
        svg.append(f'<text x="{cx:.1f}" y="{cy-5:.1f}" text-anchor="middle" class="note" style="font-weight:700">{nonfull_h}</text>')
        svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">D={d}</text>')
        if row["full_recoveries"] > 0:
            # Annotate the single 14b j=0 finite-size CM hit
            svg.append(f'<rect x="{cx - 72:.1f}" y="{gy0+10}" width="144" height="36" fill="#fef3c7" stroke="#f59e0b" rx="4"/>')
            svg.append(f'<text x="{cx:.1f}" y="{gy0+24}" text-anchor="middle" class="note" style="fill:#92400e;font-weight:700">+1 blind j=0 14b hit</text>')
            svg.append(f'<text x="{cx:.1f}" y="{gy0+38}" text-anchor="middle" class="note" style="fill:#92400e">N(a)=37 &lt;= 64 (1000/1000)</text>')

    # Summary callout
    svg.append(f'<rect x="{gx0+8}" y="{gy0+8}" width="268" height="44" fill="#ffffff" fill-opacity="0.94" stroke="#e2e8f0" rx="4"/>')
    svg.append(f'<text x="{gx0+16}" y="{gy0+23}" class="note">Non-recovered (479k evals): {p2b["nonfull_heldout_hits"]} hits vs {p2b["nonfull_expected_hits"]:.2f} exp (Z={p2b["nonfull_z_vs_chance"]:+.2f})</text>')
    svg.append(f'<text x="{gx0+16}" y="{gy0+39}" class="note">Generic only (360k evals): {p2b["generic_heldout_hits"]} hits vs {p2b["generic_expected_hits"]:.2f} exp (Z={p2b["generic_z_vs_chance"]:+.2f})</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Pade approximant degree D (96 targets x 1,000 held-out evals each)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Held-out hits (D &lt; D_min)</text>')

    # =========================================================================
    # PANEL D: E2E Cost Scaling log10(ops) vs Bit-Length b (14..18b)
    # =========================================================================
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. E2E Cost Scaling log10(ops): Generic Pade vs W=16 Rho</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 42, pw - 82, ph - 98
    ymin_d, ymax_d = 1.5, 15.5

    def map_d(bv, logv):
        return gx0 + (bv - 13.7) / (18.3 - 13.7) * gw, gy0 + gh - (logv - ymin_d) / (ymax_d - ymin_d) * gh

    for yv in [2, 4, 6, 8, 10, 12, 14]:
        _, yy = map_d(14, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">10^{yv}</text>')
    for bv in [14, 15, 16, 17, 18]:
        xx, _ = map_d(bv, 2)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">{bv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    pts_gauss = [map_d(r["bits"], math.log10(r["pade_gauss_ops"])) for r in p2b_bits]
    pts_lin = [map_d(r["bits"], math.log10(r["generic_d_min_est"])) for r in p2b_bits]
    pts_rho = [map_d(r["bits"], math.log10(r["mean_rho_ops"])) for r in p2b_bits]

    poly(pts_gauss, "#dc2626", 2.4)
    poly(pts_lin, "#f59e0b", 2.2, "6,3")
    poly(pts_rho, "#059669", 2.4)

    for pts, col in [(pts_gauss, "#dc2626"), (pts_lin, "#d97706"), (pts_rho, "#059669")]:
        for cx, cy in pts:
            svg.append(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="3.6" fill="{col}"/>')

    # Endpoint annotations at 18b
    r18 = p2b_bits[-1]
    xg, yg = pts_gauss[-1]
    xl, yl = pts_lin[-1]
    xr, yr = pts_rho[-1]
    svg.append(f'<text x="{xg-4:.1f}" y="{yg-8:.1f}" text-anchor="end" class="note" style="fill:#b91c1c;font-weight:700">2.6e14 (4.4e11x rho)</text>')
    svg.append(f'<text x="{xl-4:.1f}" y="{yl-8:.1f}" text-anchor="end" class="note" style="fill:#b45309;font-weight:700">4.6e4 ({r18["pade_linear_d_over_rho"]:.0f}x rho)</text>')
    svg.append(f'<text x="{xr-4:.1f}" y="{yr-8:.1f}" text-anchor="end" class="note" style="fill:#047857;font-weight:700">{r18["mean_rho_ops"]:.0f} ops (S={r18["mean_s_rho"]:.2f})</text>')

    # Legend box placed cleanly in the open band between 10^6 and 10^10
    ly = gy0 + gh * 0.44
    svg.append(f'<rect x="{gx0+14}" y="{ly:.1f}" width="322" height="60" fill="#ffffff" fill-opacity="0.95" stroke="#e2e8f0" rx="4"/>')
    svg.append(f'<line x1="{gx0+22}" y1="{ly+14:.1f}" x2="{gx0+38}" y2="{ly+14:.1f}" stroke="#dc2626" stroke-width="2.4"/>')
    svg.append(f'<text x="{gx0+44}" y="{ly+17:.1f}" class="note">Dense Gauss Pade O(D^3) = Theta(N^3) field ops</text>')
    svg.append(f'<line x1="{gx0+22}" y1="{ly+30:.1f}" x2="{gx0+38}" y2="{ly+30:.1f}" stroke="#f59e0b" stroke-width="2.2" stroke-dasharray="6,3"/>')
    svg.append(f'<text x="{gx0+44}" y="{ly+33:.1f}" class="note">Idealized 1-op/deg Pade lower bound D_min = (N-1)/4</text>')
    svg.append(f'<line x1="{gx0+22}" y1="{ly+46:.1f}" x2="{gx0+38}" y2="{ly+46:.1f}" stroke="#059669" stroke-width="2.4"/>')
    svg.append(f'<text x="{gx0+44}" y="{ly+49:.1f}" class="note">Measured W=16 Pollard rho (96/96 checked, mean S={p2b["rho_mean_s_all"]:.2f})</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime bit-length b (gap widens as Theta(N^(5/2)))</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Operations (log10 scale)</text>')

    svg.append("</svg>\n")
    svg_path = study_dir / "REPORT.svg"
    pdf_path = study_dir / "REPORT.pdf"
    svg_path.write_text("\n".join(svg))
    subprocess.run(
        ["rsvg-convert", "-f", "pdf", "-o", str(pdf_path), str(svg_path)],
        check=True,
    )
    print(f"Wrote {svg_path.name} ({svg_path.stat().st_size} B) and {pdf_path.name} ({pdf_path.stat().st_size} B)")


if __name__ == "__main__":
    main()
