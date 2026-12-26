#!/usr/bin/env python3
"""Generate publication-grade 4-panel vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-cjloss-knapsack-lattice-vs-ec/results.json.
"""
import json
import math
import statistics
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
    res_path = repo_root / "benchmarks" / "20261225-prime-cjloss-knapsack-lattice-vs-ec" / "results.json"
    d = json.loads(res_path.read_text())

    p1_z_cells = d["panel1_z_cells"]
    p1_mod_cells = d["panel1_mod_cells"]
    p1_sum = d["panel1_summary"]
    p2_rows = d["panel2_rows"]
    p2_sum = d["panel2_summary"]
    w1_sum = d["panel3_wall1_summary"]
    w1_by_d = d["panel3_wall1_by_density"]
    w2_rows = d["panel3_wall2_rows"]
    w2_sum = d["panel3_wall2_summary"]

    W, H = 1120, 760
    svg = []
    svg.append(f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">')
    svg.append("""<style>
  text { font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, Helvetica, Arial, sans-serif; fill: #1e293b; }
  .title { font-size: 16px; font-weight: 700; }
  .sub { font-size: 11px; fill: #475569; }
  .ptitle { font-size: 13px; font-weight: 700; fill: #0f172a; }
  .lbl { font-size: 10.5px; fill: #334155; }
  .tick { font-size: 9.5px; fill: #475569; }
  .note { font-size: 9.5px; fill: #1e293b; }
  .axis { stroke: #475569; stroke-width: 1.2; fill: none; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; fill: none; }
  .panel { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>""")
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')

    # Header
    svg.append(
        '<text x="24" y="28" class="title">'
        'Wave 80D: CJLOSS (1991) Lattice Knapsack Density Cliff &amp; Restricted-Basis Group-MITM vs Cold Prime-Order E(F_p) ECDLP'
        '</text>'
    )
    svg.append(
        f'<text x="24" y="45" class="sub">'
        f'Study PRIME-CJLOSS-KNAPSACK-LATTICE-DENSITY-VS-EC-20261225 | 416 CJLOSS runs, 16 planted MITM curves, 32 E(F_p) curves, 130 Lean 4 theorems (0 sorry) [pcc:unverified]'
        f'</text>'
    )

    # Panel boxes (2x2 grid)
    panels = [
        (20, 58, 530, 336),
        (570, 58, 530, 336),
        (20, 408, 530, 336),
        (570, 408, 530, 336),
    ]
    for px, py, pw, ph in panels:
        svg.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" class="panel"/>')

    # ========================================================================
    # PANEL A (Top-Left): CJLOSS (1991) Density Phase-Transition Cliff (Z & Z/NZ)
    # ========================================================================
    px, py, pw, ph = panels[0]
    svg.append(f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Positive Control A: CJLOSS (1991) Centered LLL Density Cliff</text>')
    svg.append(f'<text x="{px+14}" y="{py+37}" class="sub">d &lt;= 0.65: Z 120/120 (100%), Z/NZ 47/48 (97.9%) | d &gt;= 1.05: Z/NZ collapses to 3/32 (9.4%)</text>')

    gx0, gy0, gw, gh = px + 56, py + 56, pw - 78, ph - 102
    x_min, x_max = 0.30, 1.30
    def sx_a(v: float) -> float:
        return gx0 + (v - x_min) / (x_max - x_min) * gw
    def sy_a(v: float) -> float:
        return gy0 + gh - v * gh

    for yv in [0.0, 0.25, 0.5, 0.75, 1.0]:
        yy = sy_a(yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">{int(yv*100)}%</text>')
    for xv in [0.35, 0.50, 0.65, 0.85, 0.94, 1.05, 1.25]:
        xx = sx_a(xv)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv:.2f}</text>')

    # Shaded Wall 2 region d >= 1.00 and CJLOSS 0.9408 threshold line
    x94 = sx_a(0.9408)
    x10 = sx_a(1.00)
    svg.append(f'<rect x="{x10:.1f}" y="{gy0}" width="{gx0+gw-x10:.1f}" height="{gh}" fill="#fee2e2" fill-opacity="0.55"/>')
    svg.append(f'<line x1="{x94:.1f}" y1="{gy0}" x2="{x94:.1f}" y2="{gy0+gh}" stroke="#dc2626" stroke-width="1.4" stroke-dasharray="4,3"/>')
    svg.append(f'<text x="{x94-3:.1f}" y="{gy0+13}" text-anchor="end" class="tick" style="fill:#b91c1c;font-weight:700">CJLOSS 0.9408</text>')
    svg.append(f'<text x="{x10+4:.1f}" y="{gy0+25}" class="tick" style="fill:#991b1b;font-weight:700">Cold EC d &gt;= 1.00</text>')

    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Aggregate Z/NZ all dims, Z/NZ n=24, and Z n=20..24
    mod_ds = [0.35, 0.50, 0.65, 0.85, 1.05, 1.25]
    pts_mod_all = []
    pts_mod_24 = []
    for dv in mod_ds:
        sub = [c for c in p1_mod_cells if abs(c["target_density"] - dv) < 1e-6]
        r_all = sum(c["exact_recoveries"] for c in sub) / sum(c["instances"] for c in sub)
        pts_mod_all.append((dv, r_all))
        sub24 = [c for c in sub if c["n"] == 24][0]
        pts_mod_24.append((dv, sub24["exact_rate"]))

    z_ds = [0.35, 0.50, 0.65, 0.75, 0.85, 0.94, 1.05, 1.25]
    pts_z_2024 = []
    for dv in z_ds:
        sub = [c for c in p1_z_cells if abs(c["target_density"] - dv) < 1e-6 and c["n"] >= 20]
        r = sum(c["exact_recoveries"] for c in sub) / sum(c["instances"] for c in sub)
        pts_z_2024.append((dv, r))

    series_a = [
        ("Z/NZ modular (all n=12..24)", pts_mod_all, "#2563eb", "none"),
        ("Z/NZ modular (n=24)", pts_mod_24, "#0ea5e9", "3,2"),
        ("Z integer (n=20..24)", pts_z_2024, "#16a34a", "none"),
    ]
    for _, pts, col, dash in series_a:
        poly = " ".join(f"{sx_a(x):.1f},{sy_a(y):.1f}" for x, y in pts)
        da = f' stroke-dasharray="{dash}"' if dash != "none" else ""
        svg.append(f'<polyline points="{poly}" fill="none" stroke="{col}" stroke-width="2.2"{da}/>')
        for x, y in pts:
            svg.append(f'<circle cx="{sx_a(x):.1f}" cy="{sy_a(y):.1f}" r="3.4" fill="{col}" stroke="#fff" stroke-width="0.9"/>')

    # Legend A
    lx, ly = gx0 + 10, gy0 + gh - 52
    svg.append(f'<rect x="{lx-4}" y="{ly-10}" width="185" height="54" fill="#ffffff" fill-opacity="0.9" stroke="#e2e8f0" rx="3"/>')
    for idx, (lbl, _, col, dash) in enumerate(series_a):
        yy = ly + idx * 16
        da = f' stroke-dasharray="{dash}"' if dash != "none" else ""
        svg.append(f'<line x1="{lx}" y1="{yy}" x2="{lx+18}" y2="{yy}" stroke="{col}" stroke-width="2.2"{da}/>')
        svg.append(f'<text x="{lx+24}" y="{yy+3}" class="tick">{esc(lbl)}</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-11}" text-anchor="middle" class="lbl">Knapsack Density d = n / log_2(M)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Exact Secret Recovery Rate</text>')

    # ========================================================================
    # PANEL B (Top-Right): Wall 1 — Scalar CJLOSS (100%) vs x-Coord CJLOSS (0%) & Residuals
    # ========================================================================
    px, py, pw, ph = panels[1]
    svg.append(f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Wall 1: Coordinate Non-Additivity Kills x(P) CJLOSS (32 Curves)</text>')
    svg.append(
        f'<text x="{px+14}" y="{py+37}" class="sub">'
        f'Scalar CJLOSS: {w1_sum["scalar_cjloss_ec_recoveries"]}/{w1_sum["planted_instances"]} (100.0%) vs '
        f'x-Coord CJLOSS: {w1_sum["x_coord_cjloss_ec_recoveries"]}/{w1_sum["planted_instances"]} (0.0%) | '
        f'Residual max|Z|={w1_sum["residual_max_abs_z_all"]:.2f} (n={w1_sum["residual_samples"]})</text>'
    )

    # Top half: grouped bar comparison by density; Bottom half: 10-bin uniformity histogram
    # Top sub-chart
    bx0, by0, bw, bh = px + 56, py + 54, pw - 76, 108
    svg.append(f'<line x1="{bx0}" y1="{by0}" x2="{bx0}" y2="{by0+bh}" class="axis"/>')
    svg.append(f'<line x1="{bx0}" y1="{by0+bh}" x2="{bx0+bw}" y2="{by0+bh}" class="axis"/>')
    for yv in [0.0, 0.5, 1.0]:
        yy = by0 + bh - yv * bh
        svg.append(f'<line x1="{bx0}" y1="{yy:.1f}" x2="{bx0+bw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{bx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">{int(yv*100)}%</text>')

    group_w = bw / len(w1_by_d)
    for idx, row in enumerate(w1_by_d):
        cx = bx0 + (idx + 0.5) * group_w
        sr = row["scalar_cjloss_ec_recoveries"] / row["instances"]
        xr = row["x_coord_cjloss_ec_recoveries"] / row["instances"]
        h_s = sr * bh
        h_x = max(2.0, xr * bh)
        svg.append(f'<rect x="{cx-34:.1f}" y="{by0+bh-h_s:.1f}" width="30" height="{h_s:.1f}" fill="#16a34a" rx="2"/>')
        svg.append(f'<text x="{cx-19:.1f}" y="{by0+bh-h_s+14:.1f}" text-anchor="middle" class="tick" style="fill:#fff;font-weight:700">100%</text>')
        svg.append(f'<rect x="{cx+4:.1f}" y="{by0+bh-h_x:.1f}" width="30" height="{h_x:.1f}" fill="#dc2626" rx="2"/>')
        svg.append(f'<text x="{cx+19:.1f}" y="{by0+bh-8:.1f}" text-anchor="middle" class="tick" style="fill:#b91c1c;font-weight:700">0/80</text>')
        svg.append(f'<text x="{cx:.1f}" y="{by0+bh+13}" text-anchor="middle" class="tick">d = {row["target_density"]:.2f}</text>')

    svg.append(f'<rect x="{bx0+bw-150}" y="{by0+4}" width="146" height="34" fill="#ffffff" fill-opacity="0.9" stroke="#e2e8f0" rx="3"/>')
    svg.append(f'<rect x="{bx0+bw-144}" y="{by0+10}" width="10" height="8" fill="#16a34a"/>')
    svg.append(f'<text x="{bx0+bw-130}" y="{by0+18}" class="tick">Scalar (a_i, k) mod N</text>')
    svg.append(f'<rect x="{bx0+bw-144}" y="{by0+23}" width="10" height="8" fill="#dc2626"/>')
    svg.append(f'<text x="{bx0+bw-130}" y="{by0+31}" class="tick">Observable x(P_i) mod p</text>')

    # Bottom sub-chart: 10-bin x-additivity residual uniformity
    hx0, hy0, hw, hh = px + 56, py + 198, pw - 76, 102
    bins = w1_sum["residual_bin_counts"]
    exp_cnt = w1_sum["residual_samples"] / len(bins)
    y_max_h = 340.0
    svg.append(f'<text x="{hx0}" y="{hy0-6}" class="note" style="font-weight:600">x-Additivity Residual r = (x(sum eps_i P_i) - sum eps_i x(P_i)) / p (chi^2={w1_sum["residual_chi2"]:.2f}, df=9, Z_mean={w1_sum["residual_z_mean"]:+.2f})</text>')
    svg.append(f'<line x1="{hx0}" y1="{hy0}" x2="{hx0}" y2="{hy0+hh}" class="axis"/>')
    svg.append(f'<line x1="{hx0}" y1="{hy0+hh}" x2="{hx0+hw}" y2="{hy0+hh}" class="axis"/>')
    exp_y = hy0 + hh - (exp_cnt / y_max_h) * hh
    for yv in [0, 150, 300]:
        yy = hy0 + hh - (yv / y_max_h) * hh
        svg.append(f'<line x1="{hx0}" y1="{yy:.1f}" x2="{hx0+hw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{hx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}</text>')
    bar_w = hw / len(bins)
    for i, cnt in enumerate(bins):
        bh_i = (cnt / y_max_h) * hh
        xx = hx0 + i * bar_w + 4
        svg.append(f'<rect x="{xx:.1f}" y="{hy0+hh-bh_i:.1f}" width="{bar_w-8:.1f}" height="{bh_i:.1f}" fill="#3b82f6" fill-opacity="0.78" rx="2"/>')
        svg.append(f'<text x="{xx+(bar_w-8)/2:.1f}" y="{hy0+hh+12}" text-anchor="middle" class="tick">.{i}</text>')
    svg.append(f'<line x1="{hx0}" y1="{exp_y:.1f}" x2="{hx0+hw}" y2="{exp_y:.1f}" stroke="#0f172a" stroke-width="1.3" stroke-dasharray="4,3"/>')
    svg.append(f'<text x="{hx0+hw-4}" y="{exp_y-4:.1f}" text-anchor="end" class="tick" style="font-weight:700">Uniform E={exp_cnt:.0f}</text>')
    svg.append(f'<text x="{hx0+hw/2:.1f}" y="{py+ph-10}" text-anchor="middle" class="lbl">Normalized Residual Decile u = r / p in [0, 1) (EC zero-res: 0/2560 vs Z/pZ: 2560/2560)</text>')

    # ========================================================================
    # PANEL C (Bottom-Left): Positive Control B — Planted Group-MITM vs Cold W=16 <-1>-Rho
    # ========================================================================
    px, py, pw, ph = panels[2]
    svg.append(f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Positive Control B: Restricted-Basis MITM vs Cold &lt;-1&gt;-Rho</text>')
    svg.append(
        f'<text x="{px+14}" y="{py+37}" class="sub">'
        f'16/16 verified (n=8..14 &lt; b=18..24) | MITM wins 16/16: {p2_sum["min_speedup_ops30"]:.1f}x min, '
        f'{p2_sum["median_speedup_ops30"]:.1f}x median, {p2_sum["max_speedup_ops30"]:.1f}x max</text>'
    )

    cx0, cy0, cw, ch = px + 60, py + 56, pw - 82, ph - 104
    y_min_c, y_max_c = 0.0, 3.0  # log10(speedup) from 1x to 1000x
    svg.append(f'<line x1="{cx0}" y1="{cy0}" x2="{cx0}" y2="{cy0+ch}" class="axis"/>')
    svg.append(f'<line x1="{cx0}" y1="{cy0+ch}" x2="{cx0+cw}" y2="{cy0+ch}" class="axis"/>')
    for sv in [1, 5, 10, 30, 100, 300, 1000]:
        yy = cy0 + ch - (math.log10(sv) - y_min_c) / (y_max_c - y_min_c) * ch
        svg.append(f'<line x1="{cx0}" y1="{yy:.1f}" x2="{cx0+cw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{cx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">{sv}x</text>')
    y5 = cy0 + ch - math.log10(5.0) / y_max_c * ch
    svg.append(f'<line x1="{cx0}" y1="{y5:.1f}" x2="{cx0+cw}" y2="{y5:.1f}" stroke="#16a34a" stroke-width="1.2" stroke-dasharray="4,3"/>')

    step_c = cw / len(p2_rows)
    col_map = {18: "#6366f1", 20: "#2563eb", 22: "#0891b2", 24: "#059669"}
    for i, r in enumerate(p2_rows):
        sp = r["speedup_ops30"]
        bh_i = (math.log10(max(1.0, sp)) / y_max_c) * ch
        xx = cx0 + i * step_c + 3
        col = col_map[r["bits"]]
        svg.append(f'<rect x="{xx:.1f}" y="{cy0+ch-bh_i:.1f}" width="{step_c-6:.1f}" height="{bh_i:.1f}" fill="{col}" fill-opacity="0.86" rx="2"/>')
        if i % 2 == 0 or sp > 100:
            svg.append(f'<text x="{xx+(step_c-6)/2:.1f}" y="{cy0+ch-bh_i-3:.1f}" text-anchor="middle" class="tick" style="font-size:8px">{sp:.0f}x</text>')
        svg.append(f'<text x="{xx+(step_c-6)/2:.1f}" y="{cy0+ch+12}" text-anchor="middle" class="tick" style="font-size:8px">{r["bits"]}/{r["basis_n"]}</text>')

    # Legend C
    lx, ly = cx0 + 8, cy0 + 8
    svg.append(f'<rect x="{lx}" y="{ly}" width="218" height="22" fill="#ffffff" fill-opacity="0.9" stroke="#e2e8f0" rx="3"/>')
    for idx, b in enumerate([18, 20, 22, 24]):
        xx = lx + 8 + idx * 52
        svg.append(f'<rect x="{xx}" y="{ly+7}" width="9" height="9" fill="{col_map[b]}"/>')
        svg.append(f'<text x="{xx+13}" y="{ly+15}" class="tick">{b}b</text>')

    svg.append(f'<text x="{cx0+cw/2:.1f}" y="{py+ph-11}" text-anchor="middle" class="lbl">Planted Instance (curve bits b / basis dimension n)</text>')
    svg.append(f'<text x="{px+16}" y="{cy0+ch/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {cy0+ch/2:.1f})">ops30 Speedup: Cold &lt;-1&gt;-Rho / Planted MITM</text>')

    # ========================================================================
    # PANEL D (Bottom-Right): Wall 2 — Live E2E Scaling (12..18b, 24 Curves)
    # ========================================================================
    px, py, pw, ph = panels[3]
    ols = w2_sum["ols_ops30"]
    svg.append(f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Wall 2: Cold E(F_p) Scaling (d &gt;= 1.00, 24 Curves 12..18b)</text>')
    svg.append(
        f'<text x="{px+14}" y="{py+37}" class="sub">'
        f'x-CJLOSS: 0/24 | Cold MITM slope {ols["cold_binary_basis_mitm"]["slope"]:.3f} (16 KiB) vs '
        f'&lt;-1&gt;-Rho {ols["rho_neg_w16"]["slope"]:.3f} (608 B) vs Planted {ols["planted_restricted_basis_mitm"]["slope"]:.3f}</text>'
    )

    dx0, dy0, dw, dh = px + 60, py + 56, pw - 82, ph - 104
    xmin_d, xmax_d = 11.2, 18.6
    ymin_d, ymax_d = 7.5, 16.0
    def sx_d(v: float) -> float:
        return dx0 + (v - xmin_d) / (xmax_d - xmin_d) * dw
    def sy_d(v: float) -> float:
        return dy0 + dh - (v - ymin_d) / (ymax_d - ymin_d) * dh

    for yv in [8, 10, 12, 14, 16]:
        yy = sy_d(yv)
        svg.append(f'<line x1="{dx0}" y1="{yy:.1f}" x2="{dx0+dw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{dx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [12, 14, 15, 16, 17, 18]:
        xx = sx_d(xv)
        svg.append(f'<line x1="{xx:.1f}" y1="{dy0}" x2="{xx:.1f}" y2="{dy0+dh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{dy0+dh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{dx0}" y1="{dy0}" x2="{dx0}" y2="{dy0+dh}" class="axis"/>')
    svg.append(f'<line x1="{dx0}" y1="{dy0+dh}" x2="{dx0+dw}" y2="{dy0+dh}" class="axis"/>')

    solvers_d = [
        ("rho_neg_w16", "rho_mean_ops30", "#dc2626", "Cold W=16 <-1>-Rho (O(1) 608 B)"),
        ("cold_binary_basis_mitm", "cold_mitm_ops30", "#2563eb", "Cold Binary-Basis MITM (Theta(sqrt N))"),
        ("planted_restricted_basis_mitm", "planted_mitm_ops30", "#16a34a", "Planted Restricted MITM (n=floor(b/2))"),
    ]
    for key_ols, key_row, col, _ in solvers_d:
        fit = ols[key_ols]
        x1, x2 = 11.6, 18.2
        y1, y2 = fit["slope"] * x1 + fit["intercept"], fit["slope"] * x2 + fit["intercept"]
        svg.append(
            f'<line x1="{sx_d(x1):.1f}" y1="{sy_d(y1):.1f}" x2="{sx_d(x2):.1f}" y2="{sy_d(y2):.1f}" '
            f'stroke="{col}" stroke-width="2.0" stroke-opacity="0.85"/>'
        )
        for r in w2_rows:
            cx = sx_d(r["log2_n"])
            cy = sy_d(math.log2(max(1.0, r[key_row])))
            svg.append(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="3.0" fill="{col}" fill-opacity="0.78"/>')

    # Legend D
    lx, ly = dx0 + 8, dy0 + 6
    svg.append(f'<rect x="{lx}" y="{ly}" width="268" height="58" fill="#ffffff" fill-opacity="0.92" stroke="#e2e8f0" rx="3"/>')
    for idx, (key_ols, _, col, lbl) in enumerate(solvers_d):
        yy = ly + 13 + idx * 16
        fit = ols[key_ols]
        svg.append(f'<circle cx="{lx+10}" cy="{yy-3}" r="3.5" fill="{col}"/>')
        svg.append(f'<text x="{lx+20}" y="{yy}" class="tick">{esc(lbl)}: alpha={fit["slope"]:.3f}</text>')

    svg.append(f'<text x="{dx0+dw/2:.1f}" y="{py+ph-11}" text-anchor="middle" class="lbl">Curve Group Order log_2(N)</text>')
    svg.append(f'<text x="{px+16}" y="{dy0+dh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {dy0+dh/2:.1f})">Verified Solve Cost (ops30, log_2 scale)</text>')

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
