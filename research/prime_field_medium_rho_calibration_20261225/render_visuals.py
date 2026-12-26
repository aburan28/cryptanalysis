#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-medium-rho-calibration/results.json.
"""
import json
import math
import subprocess
from pathlib import Path


def main() -> None:
    study_dir = Path(__file__).resolve().parent
    repo_root = study_dir.parent.parent
    data = json.loads(
        (
            repo_root
            / "benchmarks"
            / "20261225-prime-medium-rho-calibration"
            / "results.json"
        ).read_text()
    )

    p1 = data["panel1_summary"]
    rungs = data["panel1_by_bits"]
    p2 = data["panel2_summary"]
    p2_r = data["panel2_by_r"]

    W, H = 1140, 770
    svg = []
    svg.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">'
    )
    svg.append(
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 16.5px; font-weight: 700; }
  .subtitle { font-size: 9.8px; fill: #475569; }
  .ptitle { font-size: 12.2px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 9.2px; fill: #475569; }
  .lbl { font-size: 9.8px; font-weight: 600; fill: #334155; }
  .note { font-size: 8.9px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')

    med_neg = p1["medium_rho_neg_total_over_floor"]["mean"]
    toy_neg = p1["toy_rho_neg_total_over_floor"]["mean"]
    fs_neg = p1["finite_size_fits"]["rho_neg_total_fixed_1"]

    svg.append(
        '<text x="22" y="27" class="title">Wave 55C: Prime-Field 20..44b Matched Rho/BSGS Calibration &amp; r-Adding Spectral Gap Audit</text>'
    )
    svg.append(
        f'<text x="22" y="44" class="subtitle">'
        f'LEAD-RHO-matched-rho-calibration (H-ECDLP-ff38dc) | {p1["total_verified"]}/{p1["total_solves"]} verified solves, '
        f'{p1["total_rho_replay_verified"]}/{p1["total_rho_solves"]} DP replays, {p1["aa_control_exact"]}/{p1["aa_control_runs"]} A/A exact | '
        f'med rho.neg = {med_neg:.4f}x (&lt;= 1.10x gate) | 61 Lean 4 thms (0 sorry) [pcc:unverified]</text>'
    )

    panels = [
        (20, 56, 540, 332),
        (580, 56, 540, 332),
        (20, 408, 540, 342),
        (580, 408, 540, 342),
    ]
    for x, y, w, h in panels:
        svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" class="card"/>')

    def poly(pts, color, dash="", width=2.1, rdot=3.2):
        dstr = " ".join(f"{x:.1f},{y:.1f}" for x, y in pts)
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(
            f'<polyline fill="none" stroke="{color}" stroke-width="{width}"{da} points="{dstr}"/>'
        )
        for x, y in pts:
            svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{rdot}" fill="{color}"/>')

    # =========================================================================
    # PANEL A: Toy-to-Medium Excess Ratio E[ops]/floor(N) & R(N) = 1 + c/N^beta
    # =========================================================================
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+21}" class="ptitle">A. Toy-to-Medium Excess Ratio E[ops] / floor(N) &amp; R(N) Fit</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 38, pw - 78, ph - 88
    ymin_a, ymax_a = 0.6, 2.3

    def map_a(b: float, v: float):
        xx = gx0 + (b - 18.8) / (45.2 - 18.8) * gw
        yy = gy0 + gh - (v - ymin_a) / (ymax_a - ymin_a) * gh
        return xx, yy

    # Shaded medium-tier background (32..44b)
    x_med0, _ = map_a(30.0, ymin_a)
    svg.append(
        f'<rect x="{x_med0:.1f}" y="{gy0}" width="{gx0+gw-x_med0:.1f}" height="{gh}" fill="#eff6ff" fill-opacity="0.65"/>'
    )
    svg.append(
        f'<text x="{x_med0+6:.1f}" y="{gy0+13}" class="note" style="fill:#1d4ed8;font-weight:600">Medium tier (32..44b)</text>'
    )
    svg.append(
        f'<text x="{gx0+6:.1f}" y="{gy0+13}" class="note" style="fill:#64748b">Toy tier (20..28b)</text>'
    )

    for yv in [0.6, 0.8, 1.0, 1.2, 1.4, 1.6, 1.8, 2.0, 2.2]:
        _, yy = map_a(20, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv:.1f}x</text>')
    for bv in [20, 24, 28, 32, 36, 40, 44]:
        xx, _ = map_a(bv, ymin_a)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{bv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Reference lines: 1.00x floor, 1.10x discriminator gate, 1.30x shortfall line
    for yref, col, dash, label, dy in [
        (1.00, "#334155", "2,2", "1.00x floor", 11.0),
        (1.10, "#059669", "6,3", "1.10x gate", -4.5),
        (1.30, "#dc2626", "5,3", "1.30x shortfall", -4.5),
    ]:
        _, yr = map_a(20, yref)
        svg.append(
            f'<line x1="{gx0}" y1="{yr:.1f}" x2="{gx0+gw}" y2="{yr:.1f}" stroke="{col}" stroke-width="1.1" stroke-dasharray="{dash}"/>'
        )
        svg.append(
            f'<text x="{gx0+gw-4}" y="{yr+dy:.1f}" text-anchor="end" class="note" style="fill:{col};font-weight:600">{label}</text>'
        )

    # Smooth fitted curve R(N) = 1 + c / N^beta
    fit_pts = []
    for i in range(60):
        bf = 20.0 + 24.0 * i / 59.0
        nf = 0.72 * (2.0**bf)
        rv = 1.0 + fs_neg["c"] * (nf ** (-fs_neg["beta"]))
        fit_pts.append(map_a(bf, min(ymax_a, max(ymin_a, rv))))
    d_fit = " ".join(f"{x:.1f},{y:.1f}" for x, y in fit_pts)
    svg.append(f'<polyline fill="none" stroke="#9333ea" stroke-width="1.8" stroke-dasharray="4,2" points="{d_fit}"/>')

    # Error bars for rho.negation total
    for r in rungs:
        st = r["rho_neg_total_over_floor"]
        x, ylo = map_a(r["bits"], max(ymin_a, st["ci95_low"]))
        _, yhi = map_a(r["bits"], min(ymax_a, st["ci95_high"]))
        svg.append(f'<line x1="{x:.1f}" y1="{ylo:.1f}" x2="{x:.1f}" y2="{yhi:.1f}" stroke="#2563eb" stroke-width="1.1" stroke-opacity="0.55"/>')

    pts_neg_tot = [map_a(r["bits"], r["rho_neg_total_over_floor"]["mean"]) for r in rungs]
    pts_neg_wlk = [map_a(r["bits"], r["rho_neg_walk_over_floor"]["mean"]) for r in rungs]
    pts_pln_tot = [map_a(r["bits"], r["rho_plain_total_over_floor"]["mean"]) for r in rungs]
    poly(pts_pln_tot, "#d97706", "3,2", 1.7, 2.7)
    poly(pts_neg_wlk, "#059669", "", 1.7, 2.7)
    poly(pts_neg_tot, "#2563eb", "", 2.3, 3.4)

    # Compact legend top-right of Panel A
    lx, ly = gx0 + gw - 216, gy0 + 20
    svg.append(f'<rect x="{lx}" y="{ly}" width="212" height="62" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    for idx, (col, dash, txt) in enumerate([
        ("#2563eb", "", f"rho.neg total (toy {toy_neg:.2f}x -> med {med_neg:.3f}x)"),
        ("#059669", "", f"rho.neg walk only (med {p1['medium_rho_neg_walk_over_floor']['mean']:.3f}x)"),
        ("#d97706", "3,2", f"rho.plain total (med {p1['medium_rho_plain_total_over_floor']['mean']:.3f}x)"),
        ("#9333ea", "4,2", f"Fit 1 + {fs_neg['c']:.1f}/N^{fs_neg['beta']:.2f} (R^2={fs_neg['r2']:.3f})"),
    ]):
        yy = ly + 13 + idx * 13.5
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(f'<line x1="{lx+7}" y1="{yy-3:.1f}" x2="{lx+23}" y2="{yy-3:.1f}" stroke="{col}" stroke-width="2.1"{da}/>')
        svg.append(f'<text x="{lx+28}" y="{yy:.1f}" class="note">{txt}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-10}" text-anchor="middle" class="lbl">Prime order bit-length b = ceil(log2 N)</text>')
    svg.append(
        f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">E[ops] / theoretical floor(N)</text>'
    )

    # =========================================================================
    # PANEL B: Section 5a GAE(w) Band & Scaling Slopes (20..44b)
    # =========================================================================
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+21}" class="ptitle">B. Section 5a GAE(w) Band S(w) = GAE(w)/sqrt(N) at 32..44b</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 38, pw - 78, ph - 88
    ymin_b, ymax_b = 0.6, 3.6

    def map_b(x_pos: float, v: float):
        xx = gx0 + x_pos * gw
        yy = gy0 + gh - (v - ymin_b) / (ymax_b - ymin_b) * gh
        return xx, yy

    for yv in [0.6, 1.0, 1.4, 1.8, 2.2, 2.6, 3.0, 3.4]:
        _, yy = map_b(0.0, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv:.1f}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Grouped bar chart across medium rungs 32, 36, 40, 44b showing w=0 (bar) and w=1 (top marker) for each method
    med_rungs = [r for r in rungs if r["bits"] >= 32]
    m_colors = {
        "rho_negation": ("#2563eb", "rho.negation"),
        "rho_plain": ("#d97706", "rho.plain"),
        "bsgs_negation": ("#059669", "bsgs.negation"),
    }
    methods_order = ["rho_negation", "rho_plain", "bsgs_negation"]
    group_w = gw / len(med_rungs)
    bar_w = 24.0
    for gi, r in enumerate(med_rungs):
        cx = gx0 + (gi + 0.5) * group_w
        svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{r["bits"]}b</text>')
        for mi, mkey in enumerate(methods_order):
            bx = cx + (mi - 1) * (bar_w + 5) - bar_w / 2.0
            s0, s01, s1 = r["gae_band_s"][mkey]
            col, _ = m_colors[mkey]
            _, y0 = map_b(0, s0)
            _, y01 = map_b(0, s01)
            _, y1 = map_b(0, min(ymax_b, s1))
            _, ybase = map_b(0, ymin_b)
            # Base bar for w=0 (pure group ops / sqrt(N))
            svg.append(f'<rect x="{bx:.1f}" y="{y0:.1f}" width="{bar_w:.1f}" height="{ybase-y0:.1f}" fill="{col}" fill-opacity="0.72" stroke="{col}" stroke-width="0.9"/>')
            # Whisker from w=0 to w=1 (Section 5a aux pricing band)
            mx = bx + bar_w / 2.0
            svg.append(f'<line x1="{mx:.1f}" y1="{y0:.1f}" x2="{mx:.1f}" y2="{y1:.1f}" stroke="#0f172a" stroke-width="1.3"/>')
            svg.append(f'<line x1="{mx-5:.1f}" y1="{y1:.1f}" x2="{mx+5:.1f}" y2="{y1:.1f}" stroke="#0f172a" stroke-width="1.5"/>')
            svg.append(f'<circle cx="{mx:.1f}" cy="{y01:.1f}" r="2.6" fill="#ffffff" stroke="#0f172a" stroke-width="1.2"/>')

    # Legend + OLS slope callout box in Panel B
    ols = p1["ols_scaling"]
    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="318" height="58" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    svg.append(f'<rect x="{gx0+14}" y="{gy0+14}" width="10" height="8" fill="#2563eb" fill-opacity="0.75"/>')
    svg.append(f'<text x="{gx0+28}" y="{gy0+21}" class="note">rho.neg (alpha: toy {ols["rho_neg_total_toy"]["slope"]:.3f} -&gt; med {ols["rho_neg_total_medium"]["slope"]:.3f})</text>')
    svg.append(f'<rect x="{gx0+14}" y="{gy0+28}" width="10" height="8" fill="#d97706" fill-opacity="0.75"/>')
    svg.append(f'<text x="{gx0+28}" y="{gy0+35}" class="note">rho.plain (med alpha {ols["rho_plain_total_medium"]["slope"]:.3f}; &lt;0.2% shift at 44b)</text>')
    svg.append(f'<rect x="{gx0+14}" y="{gy0+42}" width="10" height="8" fill="#059669" fill-opacity="0.75"/>')
    svg.append(f'<text x="{gx0+28}" y="{gy0+49}" class="note">bsgs.neg (med alpha {ols["bsgs_neg_total_medium"]["slope"]:.3f}; 2.0x jump w=0-&gt;1)</text>')
    svg.append(f'<text x="{gx0+gw-4}" y="{gy0+18}" text-anchor="end" class="note">bar=w=0, dot=0.1, cap=1</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-10}" text-anchor="middle" class="lbl">Medium-tier prime bit-length b</text>')
    svg.append(
        f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Cost S(w) = GAE(w) / sqrt(N)</text>'
    )

    # =========================================================================
    # PANEL C: Exact r-Adding Cayley Spectral Gap 1 - |lambda_2| & Mixing Time
    # =========================================================================
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+21}" class="ptitle">C. r-Adding Cayley Spectral Gap 1 - |lambda_2| &amp; Mixing (12..14b)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 38, pw - 96, ph - 90
    ymin_c, ymax_c = 0.0, 0.75

    def map_c_x(r_val: float):
        return gx0 + (math.log2(r_val) - 1.7) / (6.3 - 1.7) * gw

    def map_c_gap(g: float):
        return gy0 + gh - (g - ymin_c) / (ymax_c - ymin_c) * gh

    def map_c_tmix(t: float):
        lt = math.log10(max(1.0, t))
        return gy0 + gh - (lt - 0.0) / (2.6 - 0.0) * gh

    for yv in [0.0, 0.15, 0.30, 0.45, 0.60, 0.75]:
        yy = map_c_gap(yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv:.2f}</text>')
    for rv in [4, 8, 16, 20, 32, 64]:
        xx = map_c_x(rv)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">r={rv}</text>')
    # Right axis ticks for t_mix (log10)
    for tv in [1, 3, 10, 30, 100, 300]:
        yy = map_c_tmix(tv)
        svg.append(f'<text x="{gx0+gw+7}" y="{yy+3:.1f}" text-anchor="start" class="tick" style="fill:#dc2626">{tv}</text>')

    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0+gw}" y1="{gy0}" x2="{gx0+gw}" y2="{gy0+gh}" stroke="#dc2626" stroke-width="1.0"/>')

    pts_gap = [(map_c_x(row["r"]), map_c_gap(row["mean_spectral_gap"])) for row in p2_r]
    pts_tmix = [(map_c_x(row["r"]), map_c_tmix(row["mean_mixing_time_tv25"])) for row in p2_r]
    poly(pts_gap, "#2563eb", "", 2.3, 3.5)
    poly(pts_tmix, "#dc2626", "4,2", 2.0, 3.2)

    # Annotate key points
    for row in p2_r:
        if row["r"] in (4, 16, 32, 64):
            xx = map_c_x(row["r"])
            yy = map_c_gap(row["mean_spectral_gap"])
            svg.append(f'<text x="{xx:.1f}" y="{yy-8:.1f}" text-anchor="middle" class="note" style="fill:#1d4ed8;font-weight:600">{row["mean_spectral_gap"]:.3f}</text>')

    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="278" height="44" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    svg.append(f'<line x1="{gx0+14}" y1="{gy0+19}" x2="{gx0+30}" y2="{gy0+19}" stroke="#2563eb" stroke-width="2.2"/>')
    svg.append(f'<text x="{gx0+35}" y="{gy0+22}" class="note">Spectral gap 1-|lam2| (Fourier vs Lanczos &lt;= {p2["max_lam2_crosscheck_err"]:.1e})</text>')
    svg.append(f'<line x1="{gx0+14}" y1="{gy0+35}" x2="{gx0+30}" y2="{gy0+35}" stroke="#dc2626" stroke-width="2.0" stroke-dasharray="4,2"/>')
    svg.append(f'<text x="{gx0+35}" y="{gy0+38}" class="note">L1 t_mix(1/4) (degraded control gap={p2["degraded_control_mean_gap"]:.1e})</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-10}" text-anchor="middle" class="lbl">r-adding step count r (log2 scale)</text>')
    svg.append(
        f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Spectral gap 1 - |lambda_2|</text>'
    )
    svg.append(
        f'<text x="{px+pw-12}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" style="fill:#dc2626" transform="rotate(90 {px+pw-12} {gy0+gh/2:.1f})">t_mix(1/4) steps (log)</text>'
    )

    # =========================================================================
    # PANEL D: Empirical Teske Collision Factor c(r) vs r (8960 verified walks)
    # =========================================================================
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+21}" class="ptitle">D. Empirical Teske Collision Factor c(r) = E[steps] / sqrt(pi*N/2)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 38, pw - 78, ph - 90
    ymin_d, ymax_d = 0.95, 1.45

    def map_d(r_val: float, c_val: float):
        xx = gx0 + (math.log2(r_val) - 1.7) / (6.3 - 1.7) * gw
        yy = gy0 + gh - (c_val - ymin_d) / (ymax_d - ymin_d) * gh
        return xx, yy

    for yv in [1.00, 1.10, 1.20, 1.30, 1.40]:
        _, yy = map_d(4, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv:.2f}x</text>')
    for rv in [4, 8, 16, 20, 32, 64]:
        xx, _ = map_d(rv, ymin_d)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">r={rv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Ideal random-oracle floor 1.00x
    _, y100 = map_d(4, 1.00)
    svg.append(f'<line x1="{gx0}" y1="{y100:.1f}" x2="{gx0+gw}" y2="{y100:.1f}" stroke="#334155" stroke-width="1.1" stroke-dasharray="3,2"/>')
    svg.append(f'<text x="{gx0+8}" y="{y100+11:.1f}" text-anchor="start" class="note">Random-oracle floor 1.000x</text>')

    # 1 + 1.3/r theoretical Teske guide curve
    guide_pts = []
    for i in range(50):
        lr = 2.0 + 4.0 * i / 49.0
        rv = 2.0**lr
        guide_pts.append(map_d(rv, 1.0 + 1.3 / rv))
    d_guide = " ".join(f"{x:.1f},{y:.1f}" for x, y in guide_pts)
    svg.append(f'<polyline fill="none" stroke="#94a3b8" stroke-width="1.6" stroke-dasharray="5,3" points="{d_guide}"/>')

    pts_teske = [map_d(row["r"], row["mean_teske_c"]) for row in p2_r]
    poly(pts_teske, "#059669", "", 2.4, 3.6)

    for row in p2_r:
        xx, yy = map_d(row["r"], row["mean_teske_c"])
        dy = -9 if row["r"] != 20 else 14
        svg.append(f'<text x="{xx:.1f}" y="{yy+dy:.1f}" text-anchor="middle" class="note" style="fill:#047857;font-weight:700">{row["mean_teske_c"]:.3f}x</text>')

    svg.append(f'<rect x="{gx0+gw-268}" y="{gy0+8}" width="262" height="58" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    svg.append(f'<line x1="{gx0+gw-260}" y1="{gy0+21}" x2="{gx0+gw-244}" y2="{gy0+21}" stroke="#059669" stroke-width="2.3"/>')
    svg.append(f'<text x="{gx0+gw-238}" y="{gy0+24}" class="note">Empirical c(r) ({p2["teske_total_verified"]}/{p2["teske_total_runs"]} verified walks)</text>')
    svg.append(f'<line x1="{gx0+gw-260}" y1="{gy0+36}" x2="{gx0+gw-244}" y2="{gy0+36}" stroke="#94a3b8" stroke-width="1.6" stroke-dasharray="5,3"/>')
    svg.append(f'<text x="{gx0+gw-238}" y="{gy0+39}" class="note">Teske scaling guide 1 + 1.3/r</text>')
    svg.append(f'<text x="{gx0+gw-258}" y="{gy0+55}" class="note" style="fill:#b91c1c;font-weight:600">Degraded {{1,2,3,4}}*G control: c = {p2["degraded_control_mean_teske_c"]:.3f}x (off-scale)</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-10}" text-anchor="middle" class="lbl">r-adding step count r (log2 scale)</text>')
    svg.append(
        f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Teske collision constant c(r)</text>'
    )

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
