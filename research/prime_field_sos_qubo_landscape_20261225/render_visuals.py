#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-sos-qubo-landscape/results.json.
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
        (repo_root / "benchmarks" / "20261225-prime-sos-qubo-landscape" / "results.json").read_text()
    )

    p1_rows = data["panel1_by_bits_potential"]
    p1_ctrl = data["panel1_controls"]
    p1_sum = data["panel1_summary"]
    p2_rows = data["panel2_by_bits"]
    p2_sum = data["panel2_summary"]
    p3_rows = data["panel3_by_bits"]
    p3_sum = data["panel3_summary"]

    W, H = 1140, 780
    svg = []
    svg.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">'
    )
    svg.append(
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 16.5px; font-weight: 700; }
  .subtitle { font-size: 10px; fill: #4a5568; }
  .ptitle { font-size: 12.2px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 9.5px; fill: #475569; }
  .lbl { font-size: 10px; font-weight: 600; fill: #334155; }
  .note { font-size: 9px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')

    # Header
    svg.append(
        '<text x="24" y="28" class="title">Wave 54B: Lasserre/SoS Relaxations, Goemans-Williamson Rounding &amp; QUBO/Ising Landscape Audit on Prime-Order E(F_p)</text>'
    )
    svg.append(
        f'<text x="24" y="45" class="subtitle">Study PRIME-SOS-QUBO-LANDSCAPE-20261225 | 32 curves (10..16b) landscape, 32 curves (6..12b) Deg-2/Deg-4 SoS, 48 live targets (12..18b), 74 Lean 4 theorems | Wall {data["wall_s"]:.2f}s [pcc:unverified]</text>'
    )

    panels = [
        (20, 58, 540, 344),
        (580, 58, 540, 344),
        (20, 418, 540, 344),
        (580, 418, 540, 344),
    ]
    for px, py, pw, ph in panels:
        svg.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" class="card"/>')

    def poly(pts, color, dash="", width=2.1):
        d = " ".join(f"{x:.1f},{y:.1f}" for x, y in pts)
        ds = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(
            f'<polyline fill="none" stroke="{color}" stroke-width="{width}"{ds} points="{d}"/>'
        )
        for x, y in pts:
            svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.2" fill="{color}"/>')

    # -------------------------------------------------------------------------
    # PANEL A: 1-Bit-Flip Autocorrelation rho_1 (Prime E(F_p) vs Controls)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Hypercube 1-Bit-Flip Autocorrelation rho_1 (32 Curves, 10..16b)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 42, pw - 82, ph - 98
    ymin_a, ymax_a = -0.10, 1.00

    def map_a(b: float, v: float):
        xx = gx0 + (b - 9.5) / (16.5 - 9.5) * gw
        yy = gy0 + gh - (v - ymin_a) / (ymax_a - ymin_a) * gh
        return xx, yy

    for yv in [0.0, 0.2, 0.4, 0.6, 0.8, 1.0]:
        _, yy = map_a(10, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv:.1f}</text>')
    for bv in [10, 12, 14, 16]:
        xx, _ = map_a(bv, 0)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">{bv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Positive controls
    anom_pts = [map_a(r["bits"], r["rho_1"]) for r in p1_ctrl if r["potential"] == "anomalous_psi_hamming"]
    qubo_pts = [map_a(r["bits"], r["rho_1"]) for r in p1_ctrl if r["potential"] == "convex_qubo_ctrl"]
    poly(anom_pts, "#059669", width=2.4)
    poly(qubo_pts, "#0284c7", dash="5,3", width=2.0)

    # Prime E(F_p) potentials
    pot_styles = [
        ("l1_torus_x", "#dc2626", ""),
        ("hamming_x", "#ea580c", "4,2"),
        ("l2_xy", "#7c3aed", "2,2"),
        ("residue_s3", "#475569", "6,2"),
    ]
    for pot, col, dash in pot_styles:
        pts = [map_a(r["bits"], r["mean_rho1"]) for r in p1_rows if r["potential"] == pot]
        poly(pts, col, dash=dash, width=1.8)

    # Annotations & legend
    svg.append(f'<rect x="{gx0+8}" y="{gy0+60}" width="318" height="86" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    legend_a = [
        ("#059669", "", f'anomalous_psi_hamming (M_loc=1, mean rho_1={p1_sum["ctrl_anom_mean_rho1"]:.3f})'),
        ("#0284c7", "5,3", f'convex_qubo_ctrl (M_loc=1, mean rho_1={p1_sum["ctrl_qubo_mean_rho1"]:.3f})'),
        ("#dc2626", "", 'E(F_p) l1_torus_x / l2_xy / hamming_x / residue_s3'),
    ]
    for idx, (col, dsh, txt) in enumerate(legend_a):
        ly = gy0 + 76 + idx * 18
        ds = f' stroke-dasharray="{dsh}"' if dsh else ""
        svg.append(f'<line x1="{gx0+16}" y1="{ly}" x2="{gx0+34}" y2="{ly}" stroke="{col}" stroke-width="2.2"{ds}/>')
        svg.append(f'<text x="{gx0+40}" y="{ly+3}" class="note">{esc(txt)}</text>')
    svg.append(
        f'<text x="{gx0+16}" y="{gy0+134}" class="note" style="fill:#b91c1c;font-weight:700">Max |mean rho_1| on E(F_p) = {p1_sum["max_abs_mean_rho1_ec"]:.4f}; Walsh deg = b/2</text>'
    )
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Hypercube bit-length b</text>')
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Neighbor autocorrelation rho_1</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL B: Local-Minima Explosion (log10 M_loc) & Vanishing Basin
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Strict Local-Minima Explosion M_loc vs 2^b / (b+1)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 42, pw - 82, ph - 98
    ymin_b, ymax_b = -0.2, 4.0

    def map_b(b: float, logv: float):
        xx = gx0 + (b - 9.5) / (16.5 - 9.5) * gw
        yy = gy0 + gh - (logv - ymin_b) / (ymax_b - ymin_b) * gh
        return xx, yy

    for yv in [0, 1, 2, 3, 4]:
        _, yy = map_b(10, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">10^{yv}</text>')
    for bv in [10, 12, 14, 16]:
        xx, _ = map_b(bv, 0)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">{bv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Theoretical null 2^b / (b+1)
    null_pts = [map_b(b, math.log10((1 << b) / (b + 1))) for b in [10, 12, 14, 16]]
    poly(null_pts, "#0f172a", dash="5,3", width=2.2)
    l1_pts = [map_b(r["bits"], math.log10(max(1.0, r["mean_strict_minima"]))) for r in p1_rows if r["potential"] == "l1_torus_x"]
    l2_pts = [map_b(r["bits"], math.log10(max(1.0, r["mean_strict_minima"]))) for r in p1_rows if r["potential"] == "l2_xy"]
    s3_pts = [map_b(r["bits"], math.log10(max(1.0, r["mean_strict_minima"]))) for r in p1_rows if r["potential"] == "residue_s3"]
    anom_m = [map_b(b, 0.0) for b in [10, 12, 14, 16]]
    poly(l1_pts, "#dc2626", width=2.0)
    poly(l2_pts, "#7c3aed", dash="2,2", width=1.8)
    poly(s3_pts, "#ea580c", dash="4,2", width=1.8)
    poly(anom_m, "#059669", width=2.4)

    # Endpoint callouts
    x16, y16 = l1_pts[-1]
    svg.append(f'<text x="{x16-6:.1f}" y="{y16-8:.1f}" text-anchor="end" class="note" style="fill:#b91c1c;font-weight:700">3,891.5 vs 3,855.1 null</text>')
    x16a, y16a = anom_m[-1]
    svg.append(f'<text x="{x16a-6:.1f}" y="{y16a-8:.1f}" text-anchor="end" class="note" style="fill:#047857;font-weight:700">M_loc = 1 (100% basin in &lt;= b steps)</text>')

    svg.append(f'<rect x="{gx0+10}" y="{gy0+8}" width="322" height="72" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    svg.append(f'<line x1="{gx0+18}" y1="{gy0+22}" x2="{gx0+36}" y2="{gy0+22}" stroke="#0f172a" stroke-width="2.2" stroke-dasharray="5,3"/>')
    svg.append(f'<text x="{gx0+42}" y="{gy0+25}" class="note">Exact null theorem: E[M_loc] = 2^b / (b + 1)</text>')
    svg.append(f'<line x1="{gx0+18}" y1="{gy0+40}" x2="{gx0+36}" y2="{gy0+40}" stroke="#dc2626" stroke-width="2.2"/>')
    svg.append(f'<text x="{gx0+42}" y="{gy0+43}" class="note">E(F_p) cont. potentials: mean ratio = {p1_sum["continuous_strict_minima_ratio_mean"]:.4f}</text>')
    svg.append(f'<line x1="{gx0+18}" y1="{gy0+58}" x2="{gx0+36}" y2="{gy0+58}" stroke="#059669" stroke-width="2.2"/>')
    svg.append(f'<text x="{gx0+42}" y="{gy0+61}" class="note">anomalous_psi_hamming &amp; convex_qubo_ctrl (M_loc = 1)</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Hypercube bit-length b</text>')
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Strict local minima M_loc (log scale)</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL C: Lasserre Deg-2 & Deg-4 GW Rounding & Walsh Fraction Decay (6..12b)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Lasserre Deg-2/Deg-4 GW Hit Rate &amp; Walsh Variance Collapse</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 42, pw - 82, ph - 98
    ymin_c, ymax_c = -4.0, 0.25

    def map_c(b: float, logp: float):
        xx = gx0 + (b - 5.5) / (12.5 - 5.5) * gw
        yy = gy0 + gh - (logp - ymin_c) / (ymax_c - ymin_c) * gh
        return xx, yy

    for yv in [-4, -3, -2, -1, 0]:
        _, yy = map_c(6, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        lbl = "100%" if yv == 0 else f"10^{yv}"
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{lbl}</text>')
    for bv in [6, 8, 10, 12]:
        xx, _ = map_c(bv, -4)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">{bv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    def get_p2(kind, deg, field):
        return [
            map_c(r["bits"], math.log10(max(1e-4, r[field])))
            for r in p2_rows
            if r["kind"] == kind and r["degree"] == deg
        ]

    pts_ising = get_p2("planted_ising_ferromagnet", 2, "mean_gw_hit_rate")
    pts_ec_d2 = get_p2("prime_ec", 2, "mean_gw_hit_rate")
    pts_ec_d4 = get_p2("prime_ec", 4, "mean_gw_hit_rate")
    pts_null = get_p2("prime_ec", 2, "null_guess_prob")
    pts_w2 = get_p2("prime_ec", 2, "mean_walsh_frac")

    poly(pts_ising, "#059669", width=2.4)
    poly(pts_null, "#0f172a", dash="5,3", width=1.9)
    poly(pts_ec_d2, "#dc2626", width=2.1)
    poly(pts_ec_d4, "#7c3aed", dash="4,2", width=2.1)
    poly(pts_w2, "#0284c7", dash="2,2", width=1.6)

    x12, y12 = pts_ec_d2[-1]
    svg.append(f'<text x="{x12-6:.1f}" y="{y12+14:.1f}" text-anchor="end" class="note" style="fill:#b91c1c;font-weight:700">12b Deg-2: 2/4096 (Z=0.00)</text>')
    x12_4, y12_4 = pts_ec_d4[-1]
    svg.append(f'<text x="{x12_4-6:.1f}" y="{y12_4-7:.1f}" text-anchor="end" class="note" style="fill:#6d28d9;font-weight:700">12b Deg-4: 4/4096 (Z=+1.41)</text>')

    svg.append(f'<rect x="{gx0+8}" y="{gy0+104}" width="276" height="90" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    leg_c = [
        ("#059669", "", f'Planted Ising/Max-Cut/Anom ({p2_sum["ctrl_min_gw_hit_rate"]*100:.1f}..100%)'),
        ("#7c3aed", "4,2", 'E(F_p) Lasserre Deg-4 GW (6b mem -> 12b null)'),
        ("#dc2626", "", 'E(F_p) Lasserre Deg-2 GW -> collapses to null'),
        ("#0f172a", "5,3", 'Uniform random guess baseline (~2 / 2^b)'),
        ("#0284c7", "2,2", 'E(F_p) Deg-<=2 Walsh fraction eta_2'),
    ]
    for idx, (col, dsh, txt) in enumerate(leg_c):
        ly = gy0 + 118 + idx * 16
        ds = f' stroke-dasharray="{dsh}"' if dsh else ""
        svg.append(f'<line x1="{gx0+15}" y1="{ly}" x2="{gx0+33}" y2="{ly}" stroke="{col}" stroke-width="2.0"{ds}/>')
        svg.append(f'<text x="{gx0+39}" y="{ly+3}" class="note">{esc(txt)}</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Hypercube bit-length b</text>')
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Hit probability / Walsh frac (log10)</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL D: Live SA, 8-Replica PT, SD vs Matched W=16 Pollard Rho (12..18b)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Live Scaling: SA, 8-Replica PT, &amp; SD vs W=16 Pollard Rho</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 42, pw - 82, ph - 98
    ymin_d, ymax_d = 5.0, 19.5

    def map_d(b: float, log2_ops: float):
        xx = gx0 + (b - 11.7) / (18.3 - 11.7) * gw
        yy = gy0 + gh - (log2_ops - ymin_d) / (ymax_d - ymin_d) * gh
        return xx, yy

    for yv in [6, 8, 10, 12, 14, 16, 18]:
        _, yy = map_d(12, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for bv in range(12, 19):
        xx, _ = map_d(bv, 5)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">{bv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    pts_sa = [map_d(r["bits"], math.log2(r["sa_l1_evals"])) for r in p3_rows]
    pts_pt = [map_d(r["bits"], math.log2(r["pt_l1_evals"])) for r in p3_rows]
    pts_sd = [map_d(r["bits"], math.log2(r["sd_l1_evals"])) for r in p3_rows]
    pts_rho = [map_d(r["bits"], math.log2(r["rho_evals"])) for r in p3_rows]
    pts_anom = [map_d(r["bits"], math.log2(r["ctrl_anom_sa_evals"])) for r in p3_rows]

    poly(pts_sa, "#dc2626", width=2.2)
    poly(pts_pt, "#ea580c", dash="5,3", width=2.0)
    poly(pts_sd, "#7c3aed", dash="2,2", width=1.8)
    poly(pts_rho, "#059669", width=2.4)
    poly(pts_anom, "#0284c7", dash="4,2", width=2.0)

    x18s, y18s = pts_sa[-1]
    svg.append(f'<text x="{x18s-5:.1f}" y="{y18s-7:.1f}" text-anchor="end" class="note" style="fill:#b91c1c;font-weight:700">254x rho (slope {p3_sum["ols_slope_sa_l1"]:.2f})</text>')
    x18r, y18r = pts_rho[-1]
    svg.append(f'<text x="{x18r-5:.1f}" y="{y18r-7:.1f}" text-anchor="end" class="note" style="fill:#047857;font-weight:700">48/48 rho (slope {p3_sum["ols_slope_pollard_rho"]:.2f})</text>')
    x18a, y18a = pts_anom[-1]
    svg.append(f'<text x="{x18a-5:.1f}" y="{y18a-7:.1f}" text-anchor="end" class="note" style="fill:#0369a1;font-weight:700">Anom SA: 196 ops (O(b))</text>')

    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="268" height="86" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    leg_d = [
        ("#dc2626", "", f'E(F_p) Simulated Annealing l1 (slope {p3_sum["ols_slope_sa_l1"]:.2f})'),
        ("#ea580c", "5,3", f'E(F_p) 8-Replica PT l1/ham (slope {p3_sum["ols_slope_pt_l1"]:.2f}/{p3_sum["ols_slope_pt_ham"]:.2f})'),
        ("#7c3aed", "2,2", f'E(F_p) Steepest-Descent l1/ham ({p3_sum["ols_slope_sd_l1"]:.2f}/{p3_sum["ols_slope_sd_ham"]:.2f})'),
        ("#059669", "", f'Matched W=16 Pollard rho (slope {p3_sum["ols_slope_pollard_rho"]:.2f}, 48/48)'),
        ("#0284c7", "4,2", f'Anomalous ctrl SA (slope {p3_sum["ols_slope_ctrl_anom_sa"]:.2f}, 100%)'),
    ]
    for idx, (col, dsh, txt) in enumerate(leg_d):
        ly = gy0 + 20 + idx * 16
        ds = f' stroke-dasharray="{dsh}"' if dsh else ""
        svg.append(f'<line x1="{gx0+15}" y1="{ly}" x2="{gx0+33}" y2="{ly}" stroke="{col}" stroke-width="2.0"{ds}/>')
        svg.append(f'<text x="{gx0+39}" y="{ly+3}" class="note">{esc(txt)}</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime bit-length b</text>')
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Mean group evaluations (log2 scale)</text>'
    )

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
