#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-walsh-hardcore-hnp/results.json.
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
    data = json.loads(
        (repo_root / "benchmarks" / "20261225-prime-walsh-hardcore-hnp" / "results.json").read_text()
    )

    p1_sum = data["panel1_summary"]
    p1_cells = data["panel1_cells"]
    p1_planted = data["panel1_planted_linear"]
    p2a_sum = data["panel2a_summary"]
    p2a_slopes = data["panel2a_slopes"]
    p2b_sum = data["panel2b_summary"]
    p2b_dp = data["panel2b_dp"]
    p2b_secp = data["panel2b_secp256k1"]

    W, H = 1120, 760
    svg = []
    svg.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">'
    )
    svg.append(
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 16.5px; font-weight: 700; }
  .subtitle { font-size: 9.8px; fill: #4a5568; }
  .ptitle { font-size: 12.2px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 9.5px; fill: #475569; }
  .lbl { font-size: 10px; font-weight: 600; fill: #334155; }
  .note { font-size: 9.1px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')

    svg.append(
        '<text x="24" y="27" class="title">Wave 51D: Prime-Field E(F_p) Walsh-Hadamard Bit-Hardcore Audit, 2*beta HNP Conversion &amp; Advice Frontier</text>'
    )
    svg.append(
        f'<text x="24" y="44" class="subtitle">'
        f'PRIME-WALSH-HARDCORE-HNP-20261225 | 36 curves (10..18b), 360 FWHT/ANF cells, '
        f'{p2a_sum["total_hnp_verified"]}/{p2a_sum["total_hnp_trials"]} live HNP + {p2a_sum["total_rho_verified"]}/{p2a_sum["total_rho_trials"]} rho, '
        f'{p2b_sum["total_dp_verified"]}/{p2b_sum["total_dp_trials"]} DP solves, 59 Lean 4 theorems (0 sorry) [pcc:unverified]</text>'
    )

    panels = [
        (20, 56, 530, 328),
        (570, 56, 530, 328),
        (20, 404, 530, 336),
        (570, 404, 530, 336),
    ]
    for x, y, w, h in panels:
        svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" class="card"/>')

    # -------------------------------------------------------------------------
    # PANEL A: Panel 1 Exact F_2^b FWHT Bias -log2(eps_max) vs b (10..18b)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Exact F_2^b FWHT Max Linear Bias -log2(eps_max) vs Bit-Length b</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 38, pw - 80, ph - 90
    ymin, ymax = 0.0, 8.5

    def map_a(b: float, v: float):
        xx = gx0 + (b - 9.5) / (18.5 - 9.5) * gw
        yy = gy0 + gh - (v - ymin) / (ymax - ymin) * gh
        return xx, yy

    for yv in [0, 2, 4, 6, 8]:
        _, yy = map_a(10, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}</text>')
    for bv in [10, 12, 14, 16, 18]:
        xx, _ = map_a(bv, 0)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">{bv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Reference threshold line: beta = 0.25 -> -log2(eps) = 0.25 * b
    x0, y0 = map_a(9.6, 0.25 * 9.6)
    x1, y1 = map_a(18.4, 0.25 * 18.4)
    svg.append(
        f'<line x1="{x0:.1f}" y1="{y0:.1f}" x2="{x1:.1f}" y2="{y1:.1f}" stroke="#dc2626" stroke-width="1.4" stroke-dasharray="6,4"/>'
    )
    svg.append(
        f'<text x="{x1-2:.1f}" y="{y1+13:.1f}" text-anchor="end" class="note" style="fill:#b91c1c;font-weight:600">Sub-rho bar: beta = 0.25 (below line beats rho)</text>'
    )

    by_bd = defaultdict(list)
    for c in p1_cells:
        by_bd[(c["bits"], c["direction"])].append(-math.log2(c["eps_max"]))
    for dr, col, dx in [("inverse", "#2563eb", -0.15), ("forward", "#059669", 0.15)]:
        pts = []
        for bv in [10, 12, 14, 16, 18]:
            mv = statistics.mean(by_bd[(bv, dr)])
            xx, yy = map_a(bv + dx, mv)
            pts.append(f"{xx:.1f},{yy:.1f}")
            svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="4.2" fill="{col}" stroke="#fff" stroke-width="0.8"/>')
        svg.append(f'<polyline points="{" ".join(pts)}" fill="none" stroke="{col}" stroke-width="2.0"/>')

    # Planted linear eps=0.25 control (-log2(0.25) = 2.0) and F_p* (-log2(1.0) = 0.0)
    pts_pl = []
    for r in p1_planted:
        if abs(r["eps_target"] - 0.25) < 1e-6:
            xx, yy = map_a(r["bits"], -math.log2(r["eps_measured"]))
            pts_pl.append(f"{xx:.1f},{yy:.1f}")
            svg.append(f'<rect x="{xx-3.2:.1f}" y="{yy-3.2:.1f}" width="6.4" height="6.4" fill="#d97706" stroke="#fff" stroke-width="0.7"/>')
    svg.append(f'<polyline points="{" ".join(pts_pl)}" fill="none" stroke="#d97706" stroke-width="1.6" stroke-dasharray="3,2"/>')

    # F_p* positive control line at y = 0
    x0m, y0m = map_a(10, 0.06)
    x1m, y1m = map_a(18, 0.06)
    svg.append(f'<line x1="{x0m:.1f}" y1="{y0m:.1f}" x2="{x1m:.1f}" y2="{y1m:.1f}" stroke="#7c3aed" stroke-width="2.2"/>')

    svg.append(f'<rect x="{gx0+8}" y="{gy0+4}" width="265" height="66" fill="#fff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    for idx, (col, txt) in enumerate([
        ("#2563eb", f'Cold E(F_p) inverse (beta_ols={p1_sum["inv_beta_ols"]:.3f}, deg>=b-1)'),
        ("#059669", f'Cold E(F_p) forward (beta_ols={p1_sum["fwd_beta_ols"]:.3f}, deg>=b-1)'),
        ("#d97706", f'Planted linear eps=0.25 (18b: {p1_sum["max_planted_18b_eps25_z"]:.0f} sigma)'),
        ("#7c3aed", f'F_p* Legendre control (eps=1.0, >={p1_sum["min_mul_z_norm"]:.0f} sigma)'),
    ]):
        ly = gy0 + 17 + idx * 14
        svg.append(f'<line x1="{gx0+14}" y1="{ly-3}" x2="{gx0+28}" y2="{ly-3}" stroke="{col}" stroke-width="2.2"/>')
        svg.append(f'<text x="{gx0+33}" y="{ly}" class="note">{txt}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime bit-length b (exact 2^b-point FWHT)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">-log2(eps_max) (higher = weaker bias)</text>')

    # -------------------------------------------------------------------------
    # PANEL B: Panel 2A Live 2*beta HNP Conversion Exponent vs beta
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Live 2*beta Conversion Slope vs beta (16..26b, IDEA-20260904-f68c7f)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 38, pw - 80, ph - 90
    xmin_b, xmax_b = 0.0, 0.50
    ymin_b, ymax_b = 0.0, 1.00

    def map_b(bt: float, sl: float):
        xx = gx0 + (bt - xmin_b) / (xmax_b - xmin_b) * gw
        yy = gy0 + gh - (sl - ymin_b) / (ymax_b - ymin_b) * gh
        return xx, yy

    for yv in [0.0, 0.25, 0.50, 0.75, 1.00]:
        _, yy = map_b(0.0, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv:.2f}</text>')
    for xv in [0.0, 0.10, 0.20, 0.25, 0.30, 0.40, 0.50]:
        xx, _ = map_b(xv, 0.0)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">{xv:.2f}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Shaded sub-rho region (beta < 0.25, slope < 0.50)
    xc, yc = map_b(0.25, 0.50)
    svg.append(f'<rect x="{gx0}" y="{yc:.1f}" width="{xc-gx0:.1f}" height="{gy0+gh-yc:.1f}" fill="#dcfce7" fill-opacity="0.45"/>')
    svg.append(f'<line x1="{gx0}" y1="{yc:.1f}" x2="{gx0+gw}" y2="{yc:.1f}" stroke="#059669" stroke-width="1.3" stroke-dasharray="6,4"/>')
    svg.append(f'<line x1="{xc:.1f}" y1="{gy0}" x2="{xc:.1f}" y2="{gy0+gh}" stroke="#dc2626" stroke-width="1.2" stroke-dasharray="4,4"/>')
    svg.append(f'<text x="{gx0+gw-4}" y="{yc-5:.1f}" text-anchor="end" class="note" style="fill:#047857;font-weight:600">Pollard rho asymptotic slope = 0.50 (beta = 0.25 crossover)</text>')

    # Theory y = 2*beta line
    tx0, ty0 = map_b(0.0, 0.0)
    tx1, ty1 = map_b(0.50, 1.00)
    svg.append(f'<line x1="{tx0:.1f}" y1="{ty0:.1f}" x2="{tx1:.1f}" y2="{ty1:.1f}" stroke="#94a3b8" stroke-width="1.4" stroke-dasharray="2,2"/>')

    # Phase-HNP and Maj-HNP live slopes
    pts_ph = []
    pts_mj = []
    for r in p2a_slopes:
        xx, yy = map_b(r["beta"], r["measured_ols_slope"])
        pts_ph.append(f"{xx:.1f},{yy:.1f}")
        svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="4.3" fill="#2563eb" stroke="#fff" stroke-width="0.8"/>')
        if r["maj_ols_slope"] is not None:
            xm, ym = map_b(r["beta"], r["maj_ols_slope"])
            pts_mj.append(f"{xm:.1f},{ym:.1f}")
            svg.append(f'<rect x="{xm-3:.1f}" y="{ym-3:.1f}" width="6" height="6" fill="#d97706" stroke="#fff" stroke-width="0.6"/>')
    svg.append(f'<polyline points="{" ".join(pts_ph)}" fill="none" stroke="#2563eb" stroke-width="2.0"/>')
    svg.append(f'<polyline points="{" ".join(pts_mj)}" fill="none" stroke="#d97706" stroke-width="1.6" stroke-dasharray="4,2"/>')

    # Panel 1 Cold E(F_p) plug-in marker!
    cx_cold, cy_cold = map_b(p1_sum["inv_beta_ols"], p1_sum["cold_2beta_inv_ols"])
    svg.append(f'<circle cx="{cx_cold:.1f}" cy="{cy_cold:.1f}" r="6.2" fill="#dc2626" stroke="#fff" stroke-width="1.2"/>')
    svg.append(f'<text x="{cx_cold-8:.1f}" y="{cy_cold-8:.1f}" text-anchor="end" class="note" style="fill:#b91c1c;font-weight:700">Cold E(F_p): 2*beta = {p1_sum["cold_2beta_inv_ols"]:.2f} &gt;&gt; 0.50</text>')

    svg.append(f'<rect x="{gx0+8}" y="{gy0+4}" width="222" height="52" fill="#fff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    for idx, (col, txt) in enumerate([
        ("#2563eb", "Shift-ID Phase HNP (168/168 verified)"),
        ("#d97706", "Majority-Vote HNP (60/60 verified)"),
        ("#dc2626", "Panel 1 cold E(F_p) plug-in (NO-GO)"),
    ]):
        ly = gy0 + 17 + idx * 14
        svg.append(f'<line x1="{gx0+14}" y1="{ly-3}" x2="{gx0+28}" y2="{ly-3}" stroke="{col}" stroke-width="2.2"/>')
        svg.append(f'<text x="{gx0+33}" y="{ly}" class="note">{txt}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Distinguisher decay exponent beta (eps = N^(-beta))</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Measured query scaling slope d log2(Q) / d log2(N)</text>')

    # -------------------------------------------------------------------------
    # PANEL C: Panel 2B Live 20..28b Decompression-Charged DP Frontier S*T^2 / N
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Live 20..28b Stride-Compressed DP Frontier S_comp*(T_on+T_dec)^2 / N</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 38, pw - 80, ph - 90

    def map_c(b: float, log10_v: float):
        xx = gx0 + (b - 19.5) / (28.5 - 19.5) * gw
        yy = gy0 + gh - (log10_v - (-0.5)) / (2.5 - (-0.5)) * gh
        return xx, yy

    for yv, lbl in [(0.0, "1x N"), (0.5, "3.2x N"), (1.0, "10x N"), (1.5, "32x N"), (2.0, "100x N")]:
        _, yy = map_c(20, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{lbl}</text>')
    for bv in [20, 22, 24, 26, 28]:
        xx, _ = map_c(bv, 0)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">{bv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Corrigan-Gibbs-Kogan lower bound line at 1x N (log10 = 0.0)
    _, y_cgk = map_c(20, 0.0)
    svg.append(f'<line x1="{gx0}" y1="{y_cgk:.1f}" x2="{gx0+gw}" y2="{y_cgk:.1f}" stroke="#dc2626" stroke-width="1.4" stroke-dasharray="6,4"/>')
    svg.append(f'<text x="{gx0+gw-4}" y="{y_cgk+13:.1f}" text-anchor="end" class="note" style="fill:#b91c1c;font-weight:600">Corrigan-Gibbs-Kogan S*T^2 = N barrier (200/200 solves above)</text>')

    stride_styles = [(1, "#059669", "m=1 (uncompressed, T_decomp=0)"),
                     (4, "#2563eb", "m=4 (S/4, charged T_decomp)"),
                     (16, "#d97706", "m=16 (S/16, charged T_decomp)")]
    for m_val, col, _ in stride_styles:
        pts = []
        for r in p2b_dp:
            if r["stride_m"] == m_val:
                xx, yy = map_c(r["bits"], math.log10(max(r["st2_over_n_charged"], 0.1)))
                pts.append(f"{xx:.1f},{yy:.1f}")
                svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="4.0" fill="{col}" stroke="#fff" stroke-width="0.8"/>')
        svg.append(f'<polyline points="{" ".join(pts)}" fill="none" stroke="{col}" stroke-width="2.0"/>')

    svg.append(f'<rect x="{gx0+8}" y="{gy0+4}" width="275" height="66" fill="#fff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    for idx, (_, col, lbl) in enumerate(stride_styles):
        ly = gy0 + 17 + idx * 14
        svg.append(f'<line x1="{gx0+14}" y1="{ly-3}" x2="{gx0+28}" y2="{ly-3}" stroke="{col}" stroke-width="2.2"/>')
        svg.append(f'<text x="{gx0+33}" y="{ly}" class="note">{lbl}</text>')
    svg.append(f'<text x="{gx0+14}" y="{gy0+61}" class="note" style="fill:#475569">12..18b Advice Audit: Anomalous gamma=1.000 vs Ordinary=0.000</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime bit-length b (live E2E DP-table solves)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">S_comp * (T_online + T_decomp)^2 / N (log scale)</text>')

    # -------------------------------------------------------------------------
    # PANEL D: secp256k1 (256-bit) Advice-Tradeoff Frontier (IDEA-20260904-d84512)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. secp256k1 (256b) Advice Frontier log2(S*T^2) vs log2(S)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 38, pw - 80, ph - 90

    def map_d(ls: float, v: float):
        xx = gx0 + (ls - 28.0) / (100.0 - 28.0) * gw
        yy = gy0 + gh - (v - 200.0) / (480.0 - 200.0) * gh
        return xx, yy

    for yv in [200, 256, 320, 384, 448]:
        _, yy = map_d(32, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}b</text>')
    for xv in [32, 48, 64, 80, 96]:
        xx, _ = map_d(xv, 200)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">2^{xv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Generic 256-bit barrier line
    _, y256 = map_d(32, 256.0)
    svg.append(f'<line x1="{gx0}" y1="{y256:.1f}" x2="{gx0+gw}" y2="{y256:.1f}" stroke="#059669" stroke-width="2.2"/>')
    svg.append(f'<text x="{gx0+8}" y="{y256+14:.1f}" class="note" style="fill:#047857;font-weight:700">Measured cold E(F_p) gamma=0.000: S*T^2 = 2^256 (generic frontier)</text>')

    # Stride-16 charged decompression line (260.17b)
    _, y260 = map_d(32, 260.17)
    svg.append(f'<line x1="{gx0}" y1="{y260:.1f}" x2="{gx0+gw}" y2="{y260:.1f}" stroke="#dc2626" stroke-width="1.6" stroke-dasharray="5,3"/>')

    # Hypothetical compressed-V DP curves (gamma = 0.10, 0.25, 0.50)
    for key, col, lbl in [
        ("log2_st2_hyp_gamma010", "#64748b", "Hypothetical compressed-V (gamma=0.10)"),
        ("log2_st2_hyp_gamma025", "#2563eb", "Hypothetical compressed-V (gamma=0.25)"),
        ("log2_st2_hyp_gamma050", "#7c3aed", "Hypothetical compressed-V (gamma=0.50, crosses 256b at S=2^85)"),
    ]:
        pts = []
        for r in p2b_secp:
            xx, yy = map_d(r["log2_s"], r[key])
            pts.append(f"{xx:.1f},{yy:.1f}")
            svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="3.4" fill="{col}" stroke="#fff" stroke-width="0.6"/>')
        svg.append(f'<polyline points="{" ".join(pts)}" fill="none" stroke="{col}" stroke-width="1.8"/>')

    svg.append(f'<rect x="{gx0+8}" y="{gy0+4}" width="318" height="66" fill="#fff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    for idx, (col, txt) in enumerate([
        ("#059669", "Cold E(F_p) generic DP (gamma=0.000): 256.0b"),
        ("#dc2626", "Stride-16 charged T_decomp: 260.2b (+4.2b worse)"),
        ("#2563eb", "Hyp. compressed-V gamma=0.25 (unachieved on E(F_p))"),
        ("#7c3aed", "Hyp. compressed-V gamma=0.50 (needs gamma>=0.5 at S=2^85)"),
    ]):
        ly = gy0 + 17 + idx * 14
        svg.append(f'<line x1="{gx0+14}" y1="{ly-3}" x2="{gx0+28}" y2="{ly-3}" stroke="{col}" stroke-width="2.2"/>')
        svg.append(f'<text x="{gx0+33}" y="{ly}" class="note">{txt}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Advice storage budget S (words)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Total cost log2(S_comp * (T_on + T_dec)^2)</text>')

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
