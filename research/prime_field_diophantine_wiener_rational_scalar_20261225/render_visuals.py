#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-diophantine-wiener-rational-scalar/results.json.
"""
import json
import math
import statistics
import subprocess
from collections import defaultdict
from pathlib import Path


def main() -> None:
    study_dir = Path(__file__).resolve().parent
    repo_root = study_dir.parent.parent
    res_path = (
        repo_root
        / "benchmarks"
        / "20261225-prime-diophantine-wiener-rational-scalar"
        / "results.json"
    )
    data = json.loads(res_path.read_text())

    p1a = data["panel1a_summary"]
    p1b = data["panel1b_summary"]
    p2a = data["panel2a_summary"]
    p2b = data["panel2b_summary"]
    p3 = data["panel3_summary"]
    p1b_rows = data["panel1b_rows"]
    p3_rows = data["panel3_rows"]

    W, H = 1140, 780
    svg = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 16.5px; font-weight: 700; }
  .subtitle { font-size: 9.2px; fill: #4a5568; }
  .ptitle { font-size: 11.4px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 9.2px; fill: #475569; }
  .lbl { font-size: 9.8px; font-weight: 600; fill: #334155; }
  .note { font-size: 8.9px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>""",
        f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>',
        '<text x="24" y="28" class="title">Wave 70D: Diophantine Approximation, Wiener Continued Fractions &amp; Rational-Scalar E(F_p) ECDLP</text>',
        (
            f'<text x="24" y="45" class="subtitle">'
            f'PRIME-DIOPHANTINE-WIENER-RATIONAL-SCALAR-20261225 | P1A {p1a["recovered_total"]}/{p1a["total_instances"]} CF (max step {p1a["max_hit_step"]}), '
            f'P1B {p1b["mitm_verified"]}/{p1b["total_targets"]} O(N^1/4) (slope {p1b["mitm_gops_ols_slope"]:.3f}, {p1b["mean_speedup_32b"]:.1f}x at 32b), '
            f'P2A med {p2a["median_m_over_sqrt_n"]:.4f} ({p2a["wiener_strict_hits_24_28b"]}/10k strict), '
            f'P2B max|Z|={p2b["max_abs_z"]:.2f}, P3 rat slope {p3["rational_gops_ols_slope"]:.3f} ({p3["ram_bytes_ratio_22b_rat_over_rho"]:.1f}x RAM), 105 Lean thms [pcc:unverified]</text>'
        ),
    ]

    # =========================================================================
    # PANEL A (Top-Left): Panel 1B Planted O(N^{1/4}) vs W=16 Pollard Rho
    # =========================================================================
    px, py, pw, ph = 20, 62, 540, 342
    svg.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" class="card"/>')
    svg.append(
        f'<text x="{px+14}" y="{py+20}" class="ptitle">A. Positive Control 1B: Planted |a|,b &lt;= N^(1/4) Rational MITM vs W=16 Rho (16..32b)</text>'
    )
    gx0, gy0, gw, gh = px + 60, py + 38, pw - 82, ph - 82
    x_min, x_max = 15.5, 32.5
    y_min, y_max = 3.0, 20.0

    def map_a(bx: float, ly: float) -> tuple[float, float]:
        return (
            gx0 + (bx - x_min) / (x_max - x_min) * gw,
            gy0 + gh - (ly - y_min) / (y_max - y_min) * gh,
        )

    for yv in [4, 8, 12, 16, 20]:
        _, yy = map_a(x_min, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [16, 18, 20, 22, 24, 26, 28, 30, 32]:
        xx, _ = map_a(xv, y_min)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')

    by_b_mitm = defaultdict(list)
    by_b_rho = defaultdict(list)
    for r in p1b_rows:
        by_b_mitm[r["bits"]].append(r["mitm_gops"])
        by_b_rho[r["bits"]].append(r["rho_gops"])

    pts_m = " ".join(
        f"{map_a(b, math.log2(statistics.mean(by_b_mitm[b])))[0]:.1f},{map_a(b, math.log2(statistics.mean(by_b_mitm[b])))[1]:.1f}"
        for b in sorted(by_b_mitm)
    )
    pts_r = " ".join(
        f"{map_a(b, math.log2(statistics.mean(by_b_rho[b])))[0]:.1f},{map_a(b, math.log2(statistics.mean(by_b_rho[b])))[1]:.1f}"
        for b in sorted(by_b_rho)
    )
    svg.append(f'<polyline points="{pts_r}" fill="none" stroke="#d97706" stroke-width="2.2"/>')
    svg.append(f'<polyline points="{pts_m}" fill="none" stroke="#16a34a" stroke-width="2.2"/>')
    for b in sorted(by_b_mitm):
        xm, ym = map_a(b, math.log2(statistics.mean(by_b_mitm[b])))
        xr, yr = map_a(b, math.log2(statistics.mean(by_b_rho[b])))
        svg.append(f'<circle cx="{xr:.1f}" cy="{yr:.1f}" r="3.6" fill="#d97706" stroke="#ffffff" stroke-width="0.7"/>')
        svg.append(f'<circle cx="{xm:.1f}" cy="{ym:.1f}" r="3.6" fill="#16a34a" stroke="#ffffff" stroke-width="0.7"/>')

    # Legend + 1A inset
    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="268" height="58" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    svg.append(f'<line x1="{gx0+16}" y1="{gy0+20}" x2="{gx0+32}" y2="{gy0+20}" stroke="#d97706" stroke-width="2.2"/>')
    svg.append(f'<text x="{gx0+38}" y="{gy0+23}" class="note">W=16 Pollard rho (72/72): slope = {p1b["rho_gops_ols_slope"]:.3f}</text>')
    svg.append(f'<line x1="{gx0+16}" y1="{gy0+36}" x2="{gx0+32}" y2="{gy0+36}" stroke="#16a34a" stroke-width="2.2"/>')
    svg.append(f'<text x="{gx0+38}" y="{gy0+39}" class="note">Planted rat-MITM (72/72): slope = {p1b["mitm_gops_ols_slope"]:.3f} ({p1b["mean_speedup_32b"]:.0f}x at 32b)</text>')
    svg.append(f'<text x="{gx0+16}" y="{gy0+55}" class="note">Control 1A (20..48b): {p1a["recovered_total"]}/{p1a["total_instances"]} CF exact (max step {p1a["max_hit_step"]})</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-10}" text-anchor="middle" class="lbl">Prime bit-length b (log2 N)</text>')
    svg.append(f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Mean group ops (log2 scale)</text>')

    # =========================================================================
    # PANEL B (Top-Right): Exact Dirichlet Minimal-Box CDF (24,000 Cold Scalars)
    # =========================================================================
    px, py, pw, ph = 580, 62, 540, 342
    svg.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" class="card"/>')
    svg.append(
        f'<text x="{px+14}" y="{py+20}" class="ptitle">B. Exact Dirichlet Minimal-Box CDF M(k)/sqrt(N) (24 curves, 24,000 cold scalars)</text>'
    )
    gx0, gy0, gw, gh = px + 60, py + 38, pw - 82, ph - 82

    def map_b(c: float, pr: float) -> tuple[float, float]:
        return (gx0 + c * gw, gy0 + gh - pr * gh)

    for yv in [0.0, 0.25, 0.50, 0.75, 1.00]:
        _, yy = map_b(0.0, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv:.2f}</text>')
    for xv in [0.0, 0.25, 0.50, 0.75, 1.00]:
        xx, _ = map_b(xv, 0.0)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv:.2f}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')

    # Counting ceiling min(1, 4 c^2)
    ceil_pts = " ".join(
        f"{map_b(i/100.0, min(1.0, 4.0*(i/100.0)**2))[0]:.1f},{map_b(i/100.0, min(1.0, 4.0*(i/100.0)**2))[1]:.1f}"
        for i in range(0, 101, 2)
    )
    # Sharp coprime injective theory min(1, 12/pi^2 c^2) for c <= 1/sqrt(2)
    cop_pts = " ".join(
        f"{map_b(i/100.0, (12.0/math.pi**2)*(i/100.0)**2)[0]:.1f},{map_b(i/100.0, (12.0/math.pi**2)*(i/100.0)**2)[1]:.1f}"
        for i in range(0, 71, 2)
    )
    svg.append(f'<polyline points="{ceil_pts}" fill="none" stroke="#94a3b8" stroke-width="1.6" stroke-dasharray="5,4"/>')
    svg.append(f'<polyline points="{cop_pts}" fill="none" stroke="#dc2626" stroke-width="1.7" stroke-dasharray="3,2"/>')

    cdf_pts = [map_b(0.0, 0.0)] + [map_b(e["c"], e["empirical_prob"]) for e in p2a["cdf"]]
    svg.append(
        f'<polyline points="{" ".join(f"{x:.1f},{y:.1f}" for x, y in cdf_pts)}" fill="none" stroke="#2563eb" stroke-width="2.3"/>'
    )
    for e in p2a["cdf"]:
        xc, yc = map_b(e["c"], e["empirical_prob"])
        svg.append(f'<circle cx="{xc:.1f}" cy="{yc:.1f}" r="3.8" fill="#2563eb" stroke="#ffffff" stroke-width="0.7"/>')

    # Median marker
    xmed, ymed = map_b(p2a["median_m_over_sqrt_n"], 0.5)
    svg.append(f'<line x1="{xmed:.1f}" y1="{gy0+gh}" x2="{xmed:.1f}" y2="{ymed:.1f}" stroke="#0f766e" stroke-width="1.1" stroke-dasharray="3,3"/>')
    svg.append(f'<circle cx="{xmed:.1f}" cy="{ymed:.1f}" r="4.0" fill="#0f766e"/>')

    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="265" height="60" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    svg.append(f'<line x1="{gx0+16}" y1="{gy0+20}" x2="{gx0+32}" y2="{gy0+20}" stroke="#2563eb" stroke-width="2.2"/>')
    svg.append(f'<text x="{gx0+38}" y="{gy0+23}" class="note">Empirical CDF (24k/24k &lt;= sqrt(N))</text>')
    svg.append(f'<line x1="{gx0+16}" y1="{gy0+36}" x2="{gx0+32}" y2="{gy0+36}" stroke="#dc2626" stroke-width="1.8" stroke-dasharray="3,2"/>')
    svg.append(f'<text x="{gx0+38}" y="{gy0+39}" class="note">12/pi^2 * c^2 theory (med {p2a["median_m_over_sqrt_n"]:.4f} vs 0.6413)</text>')
    svg.append(f'<line x1="{gx0+16}" y1="{gy0+52}" x2="{gx0+32}" y2="{gy0+52}" stroke="#94a3b8" stroke-width="1.8" stroke-dasharray="5,4"/>')
    svg.append(f'<text x="{gx0+38}" y="{gy0+55}" class="note">Ceiling (2B+1)^2/N | strict 24..28b: {p2a["wiener_strict_hits_24_28b"]}/10k</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-10}" text-anchor="middle" class="lbl">Normalized box radius c = B / sqrt(N)</text>')
    svg.append(f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Pr[ M(k) &lt;= c * sqrt(N) ]</text>')

    # =========================================================================
    # PANEL C (Bottom-Left): Observable CF Audit (12,000 Cold Targets, 504.5k Convs)
    # =========================================================================
    px, py, pw, ph = 20, 420, 540, 342
    svg.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" class="card"/>')
    svg.append(
        f'<text x="{px+14}" y="{py+20}" class="ptitle">C. Observable Continued-Fraction Audit (12,000 cold targets, 504,500 convergents)</text>'
    )
    gx0, gy0, gw, gh = px + 60, py + 40, pw - 82, ph - 86
    channels = [
        ("x(Q)/p", p2b["hits_x_over_p"], p2b["expected_x_over_p"], p2b["z_x_over_p"]),
        ("y(Q)/p", p2b["hits_y_over_p"], p2b["expected_y_over_p"], p2b["z_y_over_p"]),
        ("(y/x)/p", p2b["hits_y_div_x_over_p"], p2b["expected_y_div_x_over_p"], p2b["z_y_div_x_over_p"]),
        ("Pooled (3x)", p2b["pooled_hits"], p2b["pooled_expected"], p2b["pooled_z"]),
    ]
    ymax_c = 4.0

    def map_cy(val: float) -> float:
        return gy0 + gh - (val / ymax_c) * gh

    for yv in [0.0, 1.0, 2.0, 3.0, 4.0]:
        yy = map_cy(yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv:.0f}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')

    slot_w = gw / len(channels)
    bar_w = 28
    for idx, (label, obs, exp, z) in enumerate(channels):
        cx = gx0 + (idx + 0.5) * slot_w
        y_obs = map_cy(obs)
        y_exp = map_cy(exp)
        h_obs = (gy0 + gh) - y_obs
        h_exp = (gy0 + gh) - y_exp
        svg.append(f'<rect x="{cx - bar_w - 3:.1f}" y="{y_obs:.1f}" width="{bar_w}" height="{max(h_obs, 1.5):.1f}" fill="#2563eb" rx="2"/>')
        svg.append(f'<rect x="{cx + 3:.1f}" y="{y_exp:.1f}" width="{bar_w}" height="{h_exp:.1f}" fill="#94a3b8" rx="2"/>')
        svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{label}</text>')
        svg.append(f'<text x="{cx:.1f}" y="{min(y_obs, y_exp) - 7:.1f}" text-anchor="middle" class="note">{obs} vs {exp:.2f} (Z={z:+.2f})</text>')

    svg.append(f'<rect x="{gx0+8}" y="{gy0+4}" width="256" height="42" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    svg.append(f'<rect x="{gx0+16}" y="{gy0+12}" width="12" height="10" fill="#2563eb"/>')
    svg.append(f'<text x="{gx0+34}" y="{gy0+21}" class="note">Observed [q_j]Q == +-[p_j]G hits</text>')
    svg.append(f'<rect x="{gx0+16}" y="{gy0+27}" width="12" height="10" fill="#94a3b8"/>')
    svg.append(f'<text x="{gx0+34}" y="{gy0+36}" class="note">Exact null E[hits] (max|Z|={p2b["max_abs_z"]:.2f} &lt; 2.0)</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-10}" text-anchor="middle" class="lbl">Observable affine coordinate ratio</text>')
    svg.append(f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Convergent hits across 12,000 cold targets</text>')

    # =========================================================================
    # PANEL D (Bottom-Right): Panel 3 Cold 14..22b Scaling & RAM Penalty
    # =========================================================================
    px, py, pw, ph = 580, 420, 540, 342
    svg.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" class="card"/>')
    svg.append(
        f'<text x="{px+14}" y="{py+20}" class="ptitle">D. Panel 3 Cold Solvers (14..22b, 216/216 verified): Locked at Omega(sqrt(N))</text>'
    )
    gx0, gy0, gw, gh = px + 60, py + 38, pw - 82, ph - 82
    dx_min, dx_max = 13.7, 22.3
    dy_min, dy_max = 6.5, 12.5

    def map_d(bx: float, ly: float) -> tuple[float, float]:
        return (
            gx0 + (bx - dx_min) / (dx_max - dx_min) * gw,
            gy0 + gh - (ly - dy_min) / (dy_max - dy_min) * gh,
        )

    for yv in [7, 8, 9, 10, 11, 12]:
        _, yy = map_d(dx_min, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in range(14, 23):
        xx, _ = map_d(xv, dy_min)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')

    b_rat, b_bsgs, b_rho = defaultdict(list), defaultdict(list), defaultdict(list)
    for r in p3_rows:
        b_rat[r["bits"]].append(r["rat_gops"])
        b_bsgs[r["bits"]].append(r["bsgs_gops"])
        b_rho[r["bits"]].append(r["rho_gops"])

    for series, color in [(b_rho, "#d97706"), (b_rat, "#dc2626"), (b_bsgs, "#2563eb")]:
        pts = " ".join(
            f"{map_d(b, math.log2(statistics.mean(series[b])))[0]:.1f},{map_d(b, math.log2(statistics.mean(series[b])))[1]:.1f}"
            for b in sorted(series)
        )
        svg.append(f'<polyline points="{pts}" fill="none" stroke="{color}" stroke-width="2.1"/>')
        for b in sorted(series):
            xx, yy = map_d(b, math.log2(statistics.mean(series[b])))
            svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="3.4" fill="{color}" stroke="#ffffff" stroke-width="0.7"/>')

    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="290" height="72" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    svg.append(f'<line x1="{gx0+16}" y1="{gy0+19}" x2="{gx0+32}" y2="{gy0+19}" stroke="#dc2626" stroke-width="2.2"/>')
    svg.append(f'<text x="{gx0+38}" y="{gy0+22}" class="note">rational_bsgs_cold: gops {p3["rational_gops_ols_slope"]:.3f}, RAM {p3["rational_ram_ols_slope"]:.3f} (64 KiB at 22b)</text>')
    svg.append(f'<line x1="{gx0+16}" y1="{gy0+34}" x2="{gx0+32}" y2="{gy0+34}" stroke="#2563eb" stroke-width="2.2"/>')
    svg.append(f'<text x="{gx0+38}" y="{gy0+37}" class="note">classic_bsgs_neg: gops {p3["bsgs_gops_ols_slope"]:.3f}, RAM {p3["bsgs_ram_ols_slope"]:.3f} (1.24x faster)</text>')
    svg.append(f'<line x1="{gx0+16}" y1="{gy0+49}" x2="{gx0+32}" y2="{gy0+49}" stroke="#d97706" stroke-width="2.2"/>')
    svg.append(f'<text x="{gx0+38}" y="{gy0+52}" class="note">W=16 Pollard rho: gops {p3["rho_gops_ols_slope"]:.3f}, O(1) RAM (720 B, {p3["ram_bytes_ratio_22b_rat_over_rho"]:.1f}x less)</text>')
    svg.append(f'<text x="{gx0+16}" y="{gy0+67}" class="note">Wiener-box B=N^(1/4) cold ablation: {p3["wiener_ablation_hits"]}/{p3["total_cold_targets"]} solved (100% fail)</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-10}" text-anchor="middle" class="lbl">Prime bit-length b (log2 N)</text>')
    svg.append(f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Mean cold group ops (log2 scale)</text>')

    svg.append("</svg>\n")
    svg_path = study_dir / "REPORT.svg"
    pdf_path = study_dir / "REPORT.pdf"
    svg_path.write_text("\n".join(svg))
    subprocess.run(
        ["rsvg-convert", "-f", "pdf", "-o", str(pdf_path), str(svg_path)],
        check=True,
    )
    print(
        f"Wrote {svg_path.name} ({svg_path.stat().st_size} B) and {pdf_path.name} ({pdf_path.stat().st_size} B)"
    )


if __name__ == "__main__":
    main()
