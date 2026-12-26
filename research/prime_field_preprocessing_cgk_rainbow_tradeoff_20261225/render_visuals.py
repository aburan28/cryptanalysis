#!/usr/bin/env python3
"""Generate publication-grade 4-panel vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-preprocessing-cgk-rainbow-tradeoff/results.json.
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
    data = json.loads(
        (
            repo_root
            / "benchmarks"
            / "20261225-prime-preprocessing-cgk-rainbow-tradeoff"
            / "results.json"
        ).read_text()
    )

    p1a_rows = data["panel1a_rows"]
    p1a_sum = data["panel1a_summary"]
    p1b_sum = data["panel1b_summary"]
    p2_rows = data["panel1b_panel2_rows"]
    p2_sum = data["panel2_summary"]
    p3_sum = data["panel3_summary"]

    W, H = 1120, 760
    svg = []
    svg.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">'
    )
    svg.append(
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 16.0px; font-weight: 700; }
  .subtitle { font-size: 9.6px; fill: #475569; }
  .ptitle { font-size: 12.0px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 9.0px; fill: #475569; }
  .lbl { font-size: 9.6px; font-weight: 600; fill: #334155; }
  .note { font-size: 8.6px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')

    svg.append(
        '<text x="24" y="27" class="title">Wave 63B: Prime-Field E(F_p) Preprocessing Time-Space Tradeoffs &amp; Corrigan-Gibbs-Kogan S*T^2 = Theta(N) Barrier</text>'
    )
    svg.append(
        '<text x="24" y="44" class="subtitle">'
        'PRIME-PREPROCESSING-CGK-RAINBOW-TRADEOFF-20261225 | P1A: 12 safe primes (192 solves) | '
        'P1B/P2: 16 curves (8,192 solves) | P3: 6,800 DP + 1,700 Kuhn-Struik | P4: 67 Lean 4 theorems (0 sorry) [pcc:unverified]</text>'
    )

    panels = [
        (20, 56, 530, 330),
        (570, 56, 530, 330),
        (20, 404, 530, 336),
        (570, 404, 530, 336),
    ]
    for x, y, w, h in panels:
        svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" class="card"/>')

    def poly_path(pts, color, width="2.0", dash=""):
        d = " ".join(f"{'M' if i == 0 else 'L'}{x:.1f},{y:.1f}" for i, (x, y) in enumerate(pts))
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(f'<path d="{d}" fill="none" stroke="{color}" stroke-width="{width}"{da}/>')

    # -------------------------------------------------------------------------
    # PANEL A: CGK Product S*T^2/N — Non-Generic F_p^* Collapse vs Generic E(F_p)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+21}" class="ptitle">A. Positive Control: F_p^* Breaks S*T^2=N vs Flat E(F_p) DP Frontier</text>'
    )
    gx0, gy0, gw, gh = px + 60, py + 38, pw - 82, ph - 84
    xmin_a, xmax_a = 13.0, 32.5
    ymin_a, ymax_a = -4.2, 1.5  # log10(S*T^2 / N)

    def map_a(lx: float, ly: float):
        xx = gx0 + (lx - xmin_a) / (xmax_a - xmin_a) * gw
        yy = gy0 + gh - (ly - ymin_a) / (ymax_a - ymin_a) * gh
        return xx, yy

    for yv in [-4, -3, -2, -1, 0, 1]:
        _, yy = map_a(14, yv)
        cls = "grid"
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="{cls}"/>')
        if yv == 0:
            svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" stroke="#dc2626" stroke-width="1.0" stroke-dasharray="4,3"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">10^{yv}</text>')
    for xv in [14, 18, 22, 26, 30]:
        xx, _ = map_a(xv, ymin_a)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # F_p^* OLS line (in log2 -> convert to log10)
    o_fp = p1a_sum["ols_log2_cgk_grp_vs_log2_r"]
    l2_to_l10 = math.log10(2.0)
    poly_path(
        [
            map_a(22.5, (o_fp["intercept"] + o_fp["slope"] * 22.5) * l2_to_l10),
            map_a(31.5, (o_fp["intercept"] + o_fp["slope"] * 31.5) * l2_to_l10),
        ],
        "#059669",
        "2.0",
        "5,3",
    )
    for r in p1a_rows:
        xx, yy = map_a(math.log2(r["r"]), math.log10(r["cgk_grp_over_r"]))
        svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="3.6" fill="#059669" stroke="#fff" stroke-width="0.6"/>')

    # E(F_p) bl_dp curve means
    bl_pts = []
    for r in p2_rows:
        m_cgk = statistics.mean([c["bl_dp"]["cgk_steps_over_n"] for c in r["cells"]])
        lx = math.log2(r["order"])
        ly = math.log10(m_cgk)
        bl_pts.append((lx, ly))
        xx, yy = map_a(lx, ly)
        svg.append(f'<rect x="{xx-3:.1f}" y="{yy-3:.1f}" width="6" height="6" fill="#2563eb" stroke="#fff" stroke-width="0.5"/>')

    o_bl = p1b_sum["ols_log2_cgk_vs_log2_n"]
    poly_path(
        [
            map_a(13.8, (o_bl["intercept"] + o_bl["slope"] * 13.8) * l2_to_l10),
            map_a(20.2, (o_bl["intercept"] + o_bl["slope"] * 20.2) * l2_to_l10),
        ],
        "#2563eb",
        "1.8",
        "5,3",
    )

    # Legend A
    svg.append(f'<rect x="{gx0+8}" y="{gy0+gh-58}" width="268" height="52" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    svg.append(f'<rect x="{gx0+14}" y="{gy0+gh-47}" width="6" height="6" fill="#2563eb"/>')
    svg.append(f'<text x="{gx0+25}" y="{gy0+gh-41}" class="note">E(F_p) BL-DP: flat slope {o_bl["slope"]:+.3f} (20b: {p2_sum["bits_20_bl_dp_cgk_mean"]:.2f})</text>')
    svg.append(f'<circle cx="{gx0+17}" cy="{gy0+gh-29}" r="3.5" fill="#059669"/>')
    svg.append(f'<text x="{gx0+25}" y="{gy0+gh-26}" class="note">F_p^* Factor Base: slope {o_fp["slope"]:+.3f} (32b: {p1a_sum["bits_32_mean_cgk_grp_r"]:.5f})</text>')
    svg.append(f'<line x1="{gx0+12}" y1="{gy0+gh-15}" x2="{gx0+22}" y2="{gy0+gh-15}" stroke="#dc2626" stroke-width="1.2" stroke-dasharray="3,2"/>')
    svg.append(f'<text x="{gx0+25}" y="{gy0+gh-12}" class="note">CGK generic frontier S*T^2 / N = 1</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-10}" text-anchor="middle" class="lbl">Group order bit-length log2(r) or log2(N)</text>')
    svg.append(f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">CGK product S*T_online^2 / N (log10)</text>')

    # -------------------------------------------------------------------------
    # PANEL B: Online Speedup T/sqrt(N) vs S & Single-Target Cold Conservation
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+21}" class="ptitle">B. E(F_p) BL-DP: Online T/sqrt(N) Speedup vs Cold Work (P+T)/sqrt(N)</text>'
    )
    gx0, gy0, gw, gh = px + 60, py + 38, pw - 82, ph - 84
    xmin_b, xmax_b = 1.5, 8.5  # log2(S): 2, 4, 6, 8
    ymin_b, ymax_b = -4.2, 4.2  # log2(steps / sqrt(N))

    def map_b(lx: float, ly: float):
        xx = gx0 + (lx - xmin_b) / (xmax_b - xmin_b) * gw
        yy = gy0 + gh - (ly - ymin_b) / (ymax_b - ymin_b) * gh
        return xx, yy

    for yv in [-4, -2, 0, 2, 4]:
        _, yy = map_b(2, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        if yv == 0:
            svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" stroke="#64748b" stroke-width="1.0" stroke-dasharray="4,3"/>')
        lbl_y = f"2^{yv}" if yv != 0 else "1.0"
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{lbl_y}</text>')
    for s_val in [4, 16, 64, 256]:
        lx = math.log2(s_val)
        xx, _ = map_b(lx, ymin_b)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">S={s_val}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Aggregate online T/sqrt(N) and cold (P+T)/sqrt(N) across 16 curves by S
    s_grid = [4, 16, 64, 256]
    on_pts = []
    cold_pts = []
    for s_idx, s_val in enumerate(s_grid):
        lx = math.log2(s_val)
        ons = []
        colds = []
        for r in p2_rows:
            sqn = math.sqrt(r["order"])
            cell = r["cells"][s_idx]["bl_dp"]
            o_val = cell["mean_online_steps"] / sqn
            c_val = cell["cold_over_sqrt_n"]
            ons.append(o_val)
            colds.append(c_val)
            x1, y1 = map_b(lx - 0.08, math.log2(o_val))
            x2, y2 = map_b(lx + 0.08, math.log2(c_val))
            svg.append(f'<circle cx="{x1:.1f}" cy="{y1:.1f}" r="2.2" fill="#2563eb" fill-opacity="0.45"/>')
            svg.append(f'<circle cx="{x2:.1f}" cy="{y2:.1f}" r="2.2" fill="#dc2626" fill-opacity="0.45"/>')
        on_pts.append(map_b(lx, math.log2(statistics.mean(ons))))
        cold_pts.append(map_b(lx, math.log2(statistics.mean(colds))))

    poly_path(on_pts, "#2563eb", "2.4")
    poly_path(cold_pts, "#dc2626", "2.4")
    for x, y in on_pts:
        svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="4.0" fill="#2563eb" stroke="#fff" stroke-width="0.9"/>')
    for x, y in cold_pts:
        svg.append(f'<rect x="{x-3.5:.1f}" y="{y-3.5:.1f}" width="7" height="7" fill="#dc2626" stroke="#fff" stroke-width="0.9"/>')

    # Reference S=1 rho line
    rho1_mean = statistics.mean([r["mean_rho1_steps"] / math.sqrt(r["order"]) for r in p2_rows])
    _, y_rho = map_b(2, math.log2(rho1_mean))
    svg.append(f'<line x1="{gx0}" y1="{y_rho:.1f}" x2="{gx0+gw}" y2="{y_rho:.1f}" stroke="#059669" stroke-width="1.3" stroke-dasharray="5,3"/>')
    svg.append(f'<text x="{gx0+gw-4}" y="{y_rho-5:.1f}" text-anchor="end" class="note" style="fill:#047857;font-weight:600">S=1 Pollard rho ({rho1_mean:.2f}*sqrt(N))</text>')

    o_ts = p1b_sum["ols_log2_t_over_sqrtn_vs_log2_s"]
    svg.append(f'<rect x="{gx0+8}" y="{gy0+gh-54}" width="265" height="48" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    svg.append(f'<circle cx="{gx0+17}" cy="{gy0+gh-41}" r="3.5" fill="#2563eb"/>')
    svg.append(f'<text x="{gx0+25}" y="{gy0+gh-38}" class="note">Online T/sqrt(N): slope {o_ts["slope"]:.3f} ({p1b_sum["bl_dp_s256_speedup_vs_rho1"]:.1f}x vs rho)</text>')
    svg.append(f'<rect x="{gx0+14}" y="{gy0+gh-29}" width="6" height="6" fill="#dc2626"/>')
    svg.append(f'<text x="{gx0+25}" y="{gy0+gh-23}" class="note">Cold (P_build+T)/sqrt(N): min {p1b_sum["bl_dp_min_cold_over_sqrtn"]:.2f} &gt;= Omega(1)</text>')
    svg.append(f'<text x="{gx0+14}" y="{gy0+gh-10}" class="note">AM-GM conservation: online speedup paid by P_build</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-10}" text-anchor="middle" class="lbl">Preprocessing table memory S (stored DPs)</text>')
    svg.append(f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Normalized EC steps / sqrt(N) (log2)</text>')

    # -------------------------------------------------------------------------
    # PANEL C: Architecture Shootout — S*T_online^2 / N vs log2(N)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+21}" class="ptitle">C. Architecture Shootout on E(F_p): S*T_online^2 / N Across 14..20b</text>'
    )
    gx0, gy0, gw, gh = px + 60, py + 38, pw - 82, ph - 84
    xmin_c, xmax_c = 13.5, 20.5
    ymin_c, ymax_c = -0.3, 4.7  # log10(CGK)

    def map_c(lx: float, ly: float):
        xx = gx0 + (lx - xmin_c) / (xmax_c - xmin_c) * gw
        yy = gy0 + gh - (ly - ymin_c) / (ymax_c - ymin_c) * gh
        return xx, yy

    for yv in [0, 1, 2, 3, 4]:
        _, yy = map_c(14, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">10^{yv}</text>')
    for xv in [14, 15, 16, 17, 18, 19, 20]:
        xx, _ = map_c(xv, ymin_c)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    archs = [
        ("oechslin_rainbow_full", "Oechslin Rainbow (K=t)", "#7c3aed", p2_sum["ols_rfull_log2_cgk_vs_log2_n"]["slope"], p2_sum["bits_20_rfull_cgk_mean"]),
        ("small_x_lookup", "Small-x Direct Lookup", "#dc2626", p2_sum["ols_sx_log2_cgk_vs_log2_n"]["slope"], p2_sum["bits_20_sx_cgk_mean"]),
        ("oechslin_rainbow_k4", "Oechslin Rainbow (K=4)", "#d97706", p2_sum["ols_rk4_log2_cgk_vs_log2_n"]["slope"], p2_sum["bits_20_rk4_cgk_mean"]),
        ("bl_dp", "Bernstein-Lange DP", "#059669", p1b_sum["ols_log2_cgk_vs_log2_n"]["slope"], p2_sum["bits_20_bl_dp_cgk_mean"]),
    ]

    # Plot bit-grouped curves (mean across S in {4,16,64,256} per curve)
    for key, label, col, slope, b20 in archs:
        pts = []
        for r in p2_rows:
            lx = math.log2(r["order"])
            val = statistics.mean([c[key]["cgk_steps_over_n"] for c in r["cells"]])
            pts.append((lx, math.log10(val)))
        pts.sort(key=lambda t: t[0])
        poly_path([map_c(x, y) for x, y in pts], col, "2.0")
        for x, y in pts:
            xx, yy = map_c(x, y)
            svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="3.0" fill="{col}" stroke="#fff" stroke-width="0.5"/>')

    svg.append(f'<rect x="{gx0+6}" y="{gy0+6}" width="256" height="66" fill="#ffffff" fill-opacity="0.94" stroke="#e2e8f0" rx="4"/>')
    for idx, (_, label, col, slope, b20) in enumerate(archs):
        ly = gy0 + 19 + idx * 14.5
        svg.append(f'<line x1="{gx0+12}" y1="{ly-3:.1f}" x2="{gx0+25}" y2="{ly-3:.1f}" stroke="{col}" stroke-width="2.2"/>')
        b20_str = f"{b20:.2f}" if b20 < 100 else f"{b20:,.0f}"
        svg.append(f'<text x="{gx0+30}" y="{ly:.1f}" class="note">{esc(label)}: slope {slope:+.2f} (20b: {b20_str})</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-10}" text-anchor="middle" class="lbl">Prime curve order log2(N)</text>')
    svg.append(f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Mean S*T_online^2 / N across S (log10)</text>')

    # -------------------------------------------------------------------------
    # PANEL D: Multi-Target AM-GM U-Curves & Optimal S*(L) = Theta(L)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+21}" class="ptitle">D. Multi-Target Amortization (14..18b): (P_build+L*T) / sqrt(L*N)</text>'
    )
    gx0, gy0, gw, gh = px + 60, py + 38, pw - 82, ph - 84
    xmin_d, xmax_d = 1.5, 8.5  # log2(S)
    ymin_d, ymax_d = 0.0, 12.2  # linear ratio

    def map_d(lx: float, ly: float):
        xx = gx0 + (lx - xmin_d) / (xmax_d - xmin_d) * gw
        yy = gy0 + gh - (ly - ymin_d) / (ymax_d - ymin_d) * gh
        return xx, yy

    for yv in [0, 2, 4, 6, 8, 10, 12]:
        _, yy = map_d(2, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}</text>')
    for s_val in [4, 16, 64, 256]:
        lx = math.log2(s_val)
        xx, _ = map_d(lx, 0)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">S={s_val}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    l_colors = {1: "#dc2626", 4: "#d97706", 16: "#2563eb", 64: "#059669"}
    for entry in p3_sum["by_l"]:
        l_val = entry["l"]
        col = l_colors[l_val]
        pts = [map_d(math.log2(c["s_mem"]), c["mean_cold_over_sqrt_ln"]) for c in entry["by_s"]]
        poly_path(pts, col, "2.2")
        for c in entry["by_s"]:
            xx, yy = map_d(math.log2(c["s_mem"]), c["mean_cold_over_sqrt_ln"])
            if c["s_mem"] == entry["s_opt"]:
                svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="5.2" fill="{col}" stroke="#0f172a" stroke-width="1.3"/>')
            else:
                svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="3.2" fill="{col}" stroke="#fff" stroke-width="0.7"/>')

    # Kuhn-Struik batch rho band (~1.11..1.54)
    ks_avg = statistics.mean([e["ks_rho_over_sqrt_ln"] for e in p3_sum["by_l"]])
    _, y_ks = map_d(2, ks_avg)
    svg.append(f'<line x1="{gx0}" y1="{y_ks:.1f}" x2="{gx0+gw}" y2="{y_ks:.1f}" stroke="#0f172a" stroke-width="1.3" stroke-dasharray="5,3"/>')
    svg.append(f'<text x="{gx0+gw-4}" y="{y_ks-4:.1f}" text-anchor="end" class="note" style="font-weight:700">Live Kuhn-Struik batch rho ({ks_avg:.2f}*sqrt(LN))</text>')

    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="228" height="78" fill="#ffffff" fill-opacity="0.94" stroke="#e2e8f0" rx="4"/>')
    for idx, entry in enumerate(p3_sum["by_l"]):
        l_val = entry["l"]
        col = l_colors[l_val]
        ly = gy0 + 19 + idx * 14.5
        svg.append(f'<line x1="{gx0+14}" y1="{ly-3:.1f}" x2="{gx0+27}" y2="{ly-3:.1f}" stroke="{col}" stroke-width="2.2"/>')
        svg.append(
            f'<text x="{gx0+32}" y="{ly:.1f}" class="note">L={l_val:2d}: S*={entry["s_opt"]:3d} (opt {entry["opt_cold_over_sqrt_ln"]:.2f}, KS {entry["ks_rho_over_sqrt_ln"]:.2f})</text>'
        )
    svg.append(f'<text x="{gx0+14}" y="{gy0+78}" class="note">Ringed dots = S*(L); 0/160 cells &lt; 1.0</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-10}" text-anchor="middle" class="lbl">Preprocessing table memory S (stored DPs)</text>')
    svg.append(f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Total cold work (P_build + L*T) / sqrt(L*N)</text>')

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
