#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-ecdsa-lattice-recurrence-vs-cold/results.json.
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
    res_path = (
        repo_root
        / "benchmarks"
        / "20261225-prime-ecdsa-lattice-recurrence-vs-cold"
        / "results.json"
    )
    data = json.loads(res_path.read_text())

    p1a_rows = data["panel1a_rows"]
    p1a_sum = data["panel1a_summary"]
    cliff_rows = data["panel2a_cliff_rows"]
    p2b_by_l = data["panel2b_summary"]["by_L"]
    p3_by_b = data["panel3_summary"]["by_B"]
    p3_rows = data["panel3_rows"]

    W, H = 1140, 780
    svg = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 16.0px; font-weight: 700; }
  .subtitle { font-size: 9.6px; fill: #475569; }
  .ptitle { font-size: 11.8px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 9.0px; fill: #475569; }
  .lbl { font-size: 9.6px; font-weight: 600; fill: #334155; }
  .note { font-size: 8.6px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>""",
        f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>',
        '<text x="24" y="28" class="title">Wave 67D: Prime-Field ECDSA Recurrence &amp; HNP Lattice Cliff vs Cold Multi-Target &amp; Montgomery Batch ECDLP</text>',
        (
            f'<text x="24" y="45" class="subtitle">'
            f'PRIME-ECDSA-LATTICE-RECURRENCE-VS-COLD-20261225 | P1A: 120/120 known &amp; unknown (a,b) vs 48/48 cold rho (16..32b) | '
            f'P1B/2A: HNP 192/192 (ell>=3) -&gt; 0/64 (ell=0) | P2B: 5952/5952 L-target rho | P3: 160/160 Mont batch + 87 Lean 4 thms [pcc:unverified]'
            f'</text>'
        ),
    ]

    panels = [
        (24, 60, 536, 336),
        (580, 60, 536, 336),
        (24, 416, 536, 340),
        (580, 416, 536, 340),
    ]
    for px, py, pw, ph in panels:
        svg.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" class="card"/>')

    # =========================================================================
    # PANEL A: Linear-Recurrence O(1) vs Cold Pollard Rho (16..32b)
    # =========================================================================
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Control 1A: O(1) Linear-Recurrence ECDSA vs Cold Pollard Rho (16..32b)</text>'
    )
    gx0, gy0, gw, gh = px + 60, py + 44, pw - 84, ph - 92
    x_min, x_max = 15.0, 33.0
    y_min, y_max = 4.0, 23.0  # log2(ops30)

    def map_ax(v: float) -> float:
        return gx0 + (v - x_min) / (x_max - x_min) * gw

    def map_ay(v: float) -> float:
        return gy0 + gh - (v - y_min) / (y_max - y_min) * gh

    for xv in [16, 20, 24, 28, 32]:
        xx = map_ax(xv)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    for yv in [5, 10, 15, 20]:
        yy = map_ay(yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    series_a = [
        ("Cold Pollard rho W=16", "rho_mean_ops30", "#dc2626", p1a_sum["ols_rho_ops30"]["slope"]),
        ("Unknown-(a,b) 4-sig quad", "unknown_mean_ops30", "#d97706", p1a_sum["ols_unknown_ops30"]["slope"]),
        ("Known-(a,b) 2-sig linear", "known_mean_ops30", "#059669", p1a_sum["ols_known_ops30"]["slope"]),
    ]
    for idx_s, (lbl, key, col, slp) in enumerate(series_a):
        pts = []
        for r in p1a_rows:
            xx = map_ax(math.log2(r["n"]))
            yy = map_ay(math.log2(r[key]))
            pts.append((xx, yy))
        pts.sort(key=lambda t: t[0])
        poly = " ".join(f"{x:.1f},{y:.1f}" for x, y in pts)
        svg.append(f'<polyline fill="none" stroke="{col}" stroke-width="1.9" points="{poly}"/>')
        for x, y in pts:
            svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="2.7" fill="{col}"/>')
        ly = gy0 + 12 + idx_s * 15
        svg.append(f'<line x1="{gx0+10}" y1="{ly-3}" x2="{gx0+26}" y2="{ly-3}" stroke="{col}" stroke-width="2.2"/>')
        svg.append(f'<text x="{gx0+32}" y="{ly}" class="note">{esc(lbl)} (slope {slp:.3f})</text>')

    spd32 = p1a_sum["bits_32_mean_known_speedup"]
    svg.append(
        f'<text x="{gx0+gw-4}" y="{gy0+gh-10}" text-anchor="end" class="note" style="font-weight:700;fill:#059669">'
        f'32b speedup: {spd32:,.0f}x (known) / {p1a_sum["bits_32_mean_unknown_speedup"]:,.0f}x (unknown)</text>'
    )
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Curve order bit-length log2(N)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">ops30 (log2 scale)</text>')

    # =========================================================================
    # PANEL B: HNP ell -> 0 Leakage Cliff & ||v_target|| / GH(L)
    # =========================================================================
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Panel 1B/2A: Exact HNP Leakage Cliff (ell: 6 -&gt; 0) vs ||v_target||/GH(L)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 44, pw - 112, ph - 92
    n_c = len(cliff_rows)

    for pct in [0, 25, 50, 75, 100]:
        yy = gy0 + gh - (pct / 100.0) * gh
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">{pct}%</text>')

    # Right axis: ||v_target||/GH(L) from 0 to 4.0
    r_max = 4.0
    for rv in [0, 1, 2, 3, 4]:
        yy = gy0 + gh - (rv / r_max) * gh
        svg.append(f'<text x="{gx0+gw+6}" y="{yy+3:.1f}" class="tick" style="fill:#7c3aed">{rv:.0f}x</text>')
    # Horizontal threshold line at ratio = 1.0
    y_thr = gy0 + gh - (1.0 / r_max) * gh
    svg.append(f'<line x1="{gx0}" y1="{y_thr:.1f}" x2="{gx0+gw}" y2="{y_thr:.1f}" stroke="#7c3aed" stroke-width="1.2" stroke-dasharray="5,3"/>')
    svg.append(f'<text x="{gx0+gw-4}" y="{y_thr-4:.1f}" text-anchor="end" class="note" style="fill:#7c3aed;font-weight:700">GH threshold = 1.0</text>')

    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0+gw}" y1="{gy0}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    step_x = gw / n_c
    ratio_pts = []
    for idx_r, r in enumerate(cliff_rows):
        cx = gx0 + (idx_r + 0.5) * step_x
        bw = 18.0
        # Babai bar (left) and Kannan bar (right)
        b_rate = r["babai_recovered"] / r["total_instances"]
        k_rate = r["kannan_recovered"] / r["total_instances"]
        bh_b = b_rate * gh
        bh_k = k_rate * gh
        svg.append(f'<rect x="{cx-bw-1:.1f}" y="{gy0+gh-bh_b:.1f}" width="{bw:.1f}" height="{bh_b:.1f}" fill="#2563eb" fill-opacity="0.85" rx="2"/>')
        svg.append(f'<rect x="{cx+1:.1f}" y="{gy0+gh-bh_k:.1f}" width="{bw:.1f}" height="{bh_k:.1f}" fill="#059669" fill-opacity="0.85" rx="2"/>')
        svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">ell={r["ell_bits"]}</text>')
        ry = gy0 + gh - min(r["mean_target_over_gh"], r_max) / r_max * gh
        ratio_pts.append((cx, ry, r["mean_target_over_gh"]))

    rpoly = " ".join(f"{x:.1f},{y:.1f}" for x, y, _ in ratio_pts)
    svg.append(f'<polyline fill="none" stroke="#7c3aed" stroke-width="2.1" points="{rpoly}"/>')
    for x, y, val in ratio_pts:
        svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.6" fill="#7c3aed" stroke="#ffffff" stroke-width="0.9"/>')
        svg.append(f'<text x="{x:.1f}" y="{y-7:.1f}" text-anchor="middle" class="note" style="fill:#6d28d9;font-weight:700">{val:.2f}</text>')

    # Legend
    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="10" height="8" fill="#2563eb" rx="1"/>')
    svg.append(f'<text x="{gx0+22}" y="{gy0+13}" class="note">Babai CVP %</text>')
    svg.append(f'<rect x="{gx0+104}" y="{gy0+6}" width="10" height="8" fill="#059669" rx="1"/>')
    svg.append(f'<text x="{gx0+118}" y="{gy0+13}" class="note">Kannan SVP %</text>')
    svg.append(f'<line x1="{gx0+208}" y1="{gy0+10}" x2="{gx0+222}" y2="{gy0+10}" stroke="#7c3aed" stroke-width="2.1"/>')
    svg.append(f'<text x="{gx0+226}" y="{gy0+13}" class="note">||v_target||/GH(L)</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Nonce top-bit leakage ell (64 instances/level, 16..28b; ell=0 cold: 0/64)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Key recovery rate (%)</text>')

    # =========================================================================
    # PANEL C: Cold Multi-Target L-Instance Kuhn-Struik Scaling (16..22b)
    # =========================================================================
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Panel 2B: Multi-Target L-Instance Kuhn-Struik Scaling vs Fixed Q_1 (16..22b)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 44, pw - 80, ph - 92
    # X-axis: log2(L) in [0, 6]; Y-axis: ratio/speedup 0..10
    y_max_c = 10.0

    def map_cx(l_val: int) -> float:
        return gx0 + (math.log2(l_val) / 6.0) * gw

    def map_cy(v: float) -> float:
        return gy0 + gh - (v / y_max_c) * gh

    for lv in [1, 4, 16, 64]:
        xx = map_cx(lv)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">L={lv}</text>')
    for yv in [1, 2, 4, 6, 8, 10]:
        yy = map_cy(yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}x</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Ideal sqrt(L) dashed reference
    ref_pts = " ".join(f"{map_cx(r['L']):.1f},{map_cy(r['sqrt_L']):.1f}" for r in p2b_by_l)
    svg.append(f'<polyline fill="none" stroke="#94a3b8" stroke-width="1.5" stroke-dasharray="5,3" points="{ref_pts}"/>')

    series_c = [
        ("All-L KS total work (~sqrt(L))", "mean_ks_all_l_ratio", "#dc2626"),
        ("KS amortized speedup/target", "mean_ks_amortized_speedup", "#059669"),
        ("Parallel 1st-hit depth speedup", "mean_first_hit_depth_speedup", "#2563eb"),
        ("Fixed Q_1 hit ratio (zero gain)", "mean_fixed_q1_ratio", "#d97706"),
    ]
    for idx_s, (lbl, key, col) in enumerate(series_c):
        pts = [(map_cx(r["L"]), map_cy(r[key]), r[key]) for r in p2b_by_l]
        poly = " ".join(f"{x:.1f},{y:.1f}" for x, y, _ in pts)
        svg.append(f'<polyline fill="none" stroke="{col}" stroke-width="2.0" points="{poly}"/>')
        for x, y, _ in pts:
            svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.2" fill="{col}"/>')
        ly = gy0 + 13 + idx_s * 14
        svg.append(f'<line x1="{gx0+10}" y1="{ly-3}" x2="{gx0+24}" y2="{ly-3}" stroke="{col}" stroke-width="2.1"/>')
        svg.append(f'<text x="{gx0+30}" y="{ly}" class="note">{esc(lbl)}</text>')

    svg.append(f'<line x1="{gx0+10}" y1="{gy0+66}" x2="{gx0+24}" y2="{gy0+66}" stroke="#94a3b8" stroke-width="1.5" stroke-dasharray="4,2"/>')
    svg.append(f'<text x="{gx0+30}" y="{gy0+69}" class="note">Ideal sqrt(L) reference (1x, 2x, 4x, 8x)</text>')

    svg.append(
        f'<text x="{gx0+gw-4}" y="{gy0+gh-8}" text-anchor="end" class="note" style="font-weight:600">'
        f'KS OLS alpha_N: 0.467..0.502 across all L (Omega(sqrt(N)) invariant)</text>'
    )
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Simultaneous cold targets L (5,952/5,952 verified solves)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Ratio / Speedup vs L = 1</text>')

    # =========================================================================
    # PANEL D: Montgomery B-Way Batch Speedup vs Omega(sqrt(N)) Exponent
    # =========================================================================
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Panel 3: Montgomery B-Way Batch Speedup vs Invariant alpha_N (16..24b)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 44, pw - 110, ph - 92
    y_max_d = 6.0

    for yv in [0, 1, 2, 3, 4, 5, 6]:
        yy = gy0 + gh - (yv / y_max_d) * gh
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}x</text>')

    # Right axis: alpha_N in [0.0, 0.75]
    a_max = 0.75
    for av in [0.0, 0.25, 0.50, 0.75]:
        yy = gy0 + gh - (av / a_max) * gh
        svg.append(f'<text x="{gx0+gw+6}" y="{yy+3:.1f}" class="tick" style="fill:#dc2626">{av:.2f}</text>')
    y_half = gy0 + gh - (0.50 / a_max) * gh
    svg.append(f'<line x1="{gx0}" y1="{y_half:.1f}" x2="{gx0+gw}" y2="{y_half:.1f}" stroke="#dc2626" stroke-width="1.1" stroke-dasharray="5,3"/>')
    svg.append(f'<text x="{gx0+gw-4}" y="{y_half-4:.1f}" text-anchor="end" class="note" style="fill:#dc2626;font-weight:700">Omega(sqrt(N)) = 0.50</text>')

    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0+gw}" y1="{gy0}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Compute 24b wall speedup as well as mean speedup across 16..24b
    r24_b1_ns = statistics.mean(r["ns_per_step"] for r in p3_rows if r["bits"] == 24 and r["B"] == 1)
    step_d = gw / len(p3_by_b)
    alpha_pts = []
    for idx_b, r in enumerate(p3_by_b):
        cx = gx0 + (idx_b + 0.5) * step_d
        bw = 22.0
        ops_spd = r["mean_ops30_step_speedup"]
        r24_ns = statistics.mean(x["ns_per_step"] for x in p3_rows if x["bits"] == 24 and x["B"] == r["B"])
        wall24_spd = r24_b1_ns / r24_ns

        h_ops = (ops_spd / y_max_d) * gh
        h_wall = (wall24_spd / y_max_d) * gh
        svg.append(f'<rect x="{cx-bw-1:.1f}" y="{gy0+gh-h_ops:.1f}" width="{bw:.1f}" height="{h_ops:.1f}" fill="#0f766e" fill-opacity="0.85" rx="2"/>')
        svg.append(f'<rect x="{cx+1:.1f}" y="{gy0+gh-h_wall:.1f}" width="{bw:.1f}" height="{h_wall:.1f}" fill="#2563eb" fill-opacity="0.85" rx="2"/>')
        svg.append(f'<text x="{cx-bw/2-1:.1f}" y="{gy0+gh-h_ops-4:.1f}" text-anchor="middle" class="note" style="font-weight:600">{ops_spd:.2f}x</text>')
        svg.append(f'<text x="{cx+bw/2+1:.1f}" y="{gy0+gh-h_wall-4:.1f}" text-anchor="middle" class="note" style="font-weight:600">{wall24_spd:.2f}x</text>')
        svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">B={r["B"]}</text>')

        al = r["ols_group_steps"]["slope"]
        alo = r["ols_group_steps"]["ci95_lo"]
        ahi = r["ols_group_steps"]["ci95_hi"]
        ay = gy0 + gh - (al / a_max) * gh
        ay_lo = gy0 + gh - (max(0.0, alo) / a_max) * gh
        ay_hi = gy0 + gh - (min(a_max, ahi) / a_max) * gh
        svg.append(f'<line x1="{cx:.1f}" y1="{ay_lo:.1f}" x2="{cx:.1f}" y2="{ay_hi:.1f}" stroke="#dc2626" stroke-width="1.6"/>')
        alpha_pts.append((cx, ay, al))

    apoly = " ".join(f"{x:.1f},{y:.1f}" for x, y, _ in alpha_pts)
    svg.append(f'<polyline fill="none" stroke="#dc2626" stroke-width="2.0" points="{apoly}"/>')
    for x, y, al in alpha_pts:
        svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.6" fill="#dc2626" stroke="#ffffff" stroke-width="0.9"/>')

    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="10" height="8" fill="#0f766e" rx="1"/>')
    svg.append(f'<text x="{gx0+22}" y="{gy0+13}" class="note">ops30/step speedup</text>')
    svg.append(f'<rect x="{gx0+130}" y="{gy0+6}" width="10" height="8" fill="#2563eb" rx="1"/>')
    svg.append(f'<text x="{gx0+144}" y="{gy0+13}" class="note">24b wall/step speedup</text>')
    svg.append(f'<circle cx="{gx0+268}" cy="{gy0+10}" r="3.5" fill="#dc2626"/>')
    svg.append(f'<text x="{gx0+276}" y="{gy0+13}" class="note">alpha_N (95% CI)</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Montgomery batch size B (10,240/10,240 exact batches; 160/160 solves)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Per-step speedup vs B = 1</text>')

    svg.append("</svg>\n")
    svg_path = study_dir / "REPORT.svg"
    pdf_path = study_dir / "REPORT.pdf"
    svg_path.write_text("\n".join(svg))
    subprocess.run(
        ["rsvg-convert", "-f", "pdf", "-o", str(pdf_path), str(svg_path)],
        check=True,
    )
    print(
        f"Wrote {svg_path.name} ({svg_path.stat().st_size} B) and "
        f"{pdf_path.name} ({pdf_path.stat().st_size} B)"
    )


if __name__ == "__main__":
    main()
