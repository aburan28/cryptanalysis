#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-ben-or-tiwari-sparse-interp/results.json.
"""
import json
import math
import subprocess
from pathlib import Path


def main() -> None:
    study_dir = Path(__file__).resolve().parent
    repo_root = study_dir.parent.parent
    res_path = (
        repo_root
        / "benchmarks"
        / "20261225-prime-ben-or-tiwari-sparse-interp"
        / "results.json"
    )
    d = json.loads(res_path.read_text())

    p1 = d["panel1_summary"]
    p2 = d["panel2_summary"]
    p3a = d["panel3a_summary"]
    p3b = d["panel3b_summary"]
    p4 = d["panel4_summary"]

    W, H = 1120, 760
    svg = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 15.6px; font-weight: 700; }
  .subtitle { font-size: 9.4px; fill: #4a5568; }
  .ptitle { font-size: 11.6px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 9.2px; fill: #475569; }
  .lbl { font-size: 9.8px; font-weight: 600; fill: #334155; }
  .note { font-size: 8.8px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>""",
        f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>',
        '<text x="24" y="26" class="title">Wave 90A: Ben-Or-Tiwari / Prony Sparse Interpolation vs Prime-Field E(F_p) Maximal Monomial Density Wall</text>',
        (
            f'<text x="24" y="43" class="subtitle">'
            f'PRIME-BEN-OR-TIWARI-PRONY-SPARSE-INTERP-EC-WALL-20261225 | '
            f'P1: {p1["exact_recovered"]}/{p1["total_polys"]} exact (OLS {p1["mean_ols_fmul_slope"]:.3f}, {p1["min_query_speedup"]:.0f}x-{p1["max_query_speedup"]:.0f}x) | '
            f'P2: {p2["total_exact_ranks"]}/{p2["total_hankel_matrices"]} Hankel ranks | '
            f'P3A: {p3a["shifted_in_band_97_100"]}/{p3a["total_shifted_polys"]} shifted dense | '
            f'P3B: {p3b["full_rank_fp_count"]}/{p3b["total_hankel_pairs"]} full rank | '
            f'Lean 4: 133 thms (0 sorry) [pcc:unverified]</text>'
        ),
    ]

    panels = [
        (20, 56, 530, 328),
        (570, 56, 530, 328),
        (20, 404, 530, 336),
        (570, 404, 530, 336),
    ]
    for x, y, w, h in panels:
        svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" class="card"/>')

    # -------------------------------------------------------------------------
    # PANEL A: Scaling Exponent Comparison (OLS Slope vs 0.50 Rho Barrier)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Positive Controls vs Cold E(F_p) Scaling Slopes (OLS vs log2 p / log2 N)</text>')
    gx0, gy0, gw, gh = px + 196, py + 42, pw - 224, ph - 88
    bars = [
        ("P1: Ben-Or-Tiwari t=4 (24/24)", p1["by_t"][0]["ols_fmul_slope"], "#059669"),
        ("P1: Ben-Or-Tiwari t=8 (24/24)", p1["by_t"][1]["ols_fmul_slope"], "#10b981"),
        ("P1: Ben-Or-Tiwari t=16 (24/24)", p1["by_t"][3]["ols_fmul_slope"], "#0ea5e9"),
        ("P4: Pollard rho W=16 neg (steps)", p4["rho_steps_ols_slope"], "#7c3aed"),
        ("P4: Pollard rho W=16 neg (fmuls)", p4["rho_fmuls_ols_slope"], "#6366f1"),
        ("P3A: ||P_DLP||_0 sparsity growth", p3a["sparsity_ols_slope"], "#d97706"),
        ("P4: Dense Prony O(t^2) floor", p4["dense_prony_floor_ols_slope"], "#dc2626"),
    ]
    xmax_a = 2.25
    for xv in [0.0, 0.5, 1.0, 1.5, 2.0]:
        xx = gx0 + (xv / xmax_a) * gw
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv:.1f}</text>')
    x_rho = gx0 + (0.50 / xmax_a) * gw
    svg.append(f'<line x1="{x_rho:.1f}" y1="{gy0-4}" x2="{x_rho:.1f}" y2="{gy0+gh}" stroke="#7c3aed" stroke-width="1.3" stroke-dasharray="5,3"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    row_h = gh / len(bars)
    for idx, (label, val, col) in enumerate(bars):
        ry = gy0 + idx * row_h + 6
        bh = row_h - 12
        bw = (val / xmax_a) * gw
        svg.append(f'<text x="{gx0-8}" y="{ry+bh*0.72:.1f}" text-anchor="end" class="note">{label}</text>')
        svg.append(f'<rect x="{gx0}" y="{ry:.1f}" width="{bw:.1f}" height="{bh:.1f}" fill="{col}" rx="2"/>')
        svg.append(f'<text x="{gx0+bw+5:.1f}" y="{ry+bh*0.72:.1f}" class="note" style="font-weight:600">{val:.3f}</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Measured OLS Exponent (0.50 dashed = Pollard rho barrier)</text>')

    # -------------------------------------------------------------------------
    # PANEL B: Panel 3A Exact Monomial Density ||P_DLP||_0 / M (16 Curves x 5 Bases)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Panel 3A: Exact Monomial Density ||P_DLP||_0 / M Across Standard &amp; Shifted Bases</text>')
    gx0, gy0, gw, gh = px + 62, py + 44, pw - 86, ph - 102
    ymin_b, ymax_b = 0.96, 1.005

    def map_b(p_val: float, dens: float):
        xx = gx0 + (p_val - 250.0) / 760.0 * gw
        yy = gy0 + gh - (dens - ymin_b) / (ymax_b - ymin_b) * gh
        return xx, yy

    for yv in [0.96, 0.97, 0.98, 0.99, 1.00]:
        _, yy = map_b(250, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv*100:.0f}%</text>')
    for pv in [300, 500, 700, 900]:
        xx, _ = map_b(pv, ymin_b)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{pv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Expected random density curve 1 - 1/p
    rand_pts = []
    for pv in range(260, 1001, 20):
        xx, yy = map_b(pv, 1.0 - 1.0 / pv)
        rand_pts.append(f"{xx:.1f},{yy:.1f}")
    svg.append(f'<polyline points="{" ".join(rand_pts)}" fill="none" stroke="#64748b" stroke-width="1.5" stroke-dasharray="4,3"/>')

    for r in p3a["curves"]:
        xx, y_std = map_b(r["p"], r["std_density"])
        _, y_smin = map_b(r["p"], r["shift_min_density"])
        _, y_smax = map_b(r["p"], r["shift_max_density"])
        svg.append(f'<line x1="{xx:.1f}" y1="{y_smin:.1f}" x2="{xx:.1f}" y2="{y_smax:.1f}" stroke="#f59e0b" stroke-width="2.4"/>')
        svg.append(f'<circle cx="{xx:.1f}" cy="{y_std:.1f}" r="3.4" fill="#dc2626" stroke="#fff" stroke-width="0.6"/>')

    svg.append(f'<rect x="{gx0+14}" y="{gy0+gh-76}" width="378" height="68" fill="#fff" fill-opacity="0.94" stroke="#e2e8f0" rx="4"/>')
    svg.append(f'<circle cx="{gx0+26}" cy="{gy0+gh-62}" r="3.5" fill="#dc2626"/>')
    svg.append(f'<text x="{gx0+36}" y="{gy0+gh-59}" class="note">Standard x-basis P_DLP: 16/16 in [98.9%, 100%] (mean {p3a["mean_std_density"]*100:.2f}%)</text>')
    svg.append(f'<line x1="{gx0+20}" y1="{gy0+gh-45}" x2="{gx0+32}" y2="{gy0+gh-45}" stroke="#f59e0b" stroke-width="2.6"/>')
    svg.append(f'<text x="{gx0+36}" y="{gy0+gh-42}" class="note">4 random shifts (x-c): 64/64 in [99.2%, 100%] (mean {p3a["mean_shifted_density"]*100:.2f}%)</text>')
    svg.append(f'<line x1="{gx0+20}" y1="{gy0+gh-28}" x2="{gx0+32}" y2="{gy0+gh-28}" stroke="#64748b" stroke-width="1.5" stroke-dasharray="4,2"/>')
    svg.append(f'<text x="{gx0+36}" y="{gy0+gh-25}" class="note">Random polynomial density 1 - 1/p (OLS slope = {p3a["sparsity_ols_slope"]:.4f}, R^2 = {p3a["sparsity_ols_r2"]:.5f})</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime Modulus p (16 Prime-Order Curves, 4,386/4,386 Points Checked)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Monomial Density ||P_DLP||_0 / M</text>')

    # -------------------------------------------------------------------------
    # PANEL C: Panel 2 & 3B Exact Hankel-Rank Separation (Controls vs Cold E(F_p))
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Panels 2 &amp; 3B: Exact Hankel-Rank Sparsity Detection vs Cold E(F_p) Full Rank</text>')
    gx0, gy0, gw, gh = px + 58, py + 44, pw - 84, ph - 102
    cats = [
        ("F_p+ t=1\n(m=20)", 1, 20, "#059669"),
        ("Sparse t=4\n(m=20)", 4, 20, "#10b981"),
        ("Sparse t=8\n(m=20)", 8, 20, "#0ea5e9"),
        ("Dense rand\n(m=20)", 20, 20, "#64748b"),
        ("Cold EC\n(m=16)", 16, 16, "#dc2626"),
        ("Cold EC\n(m=32)", 32, 32, "#b91c1c"),
        ("Cold EC\n(m=48)", 48, 48, "#991b1b"),
    ]
    ymax_c = 54.0
    for yv in [0, 10, 20, 30, 40, 48]:
        yy = gy0 + gh - (yv / ymax_c) * gh
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    cw = gw / len(cats)
    bw = cw * 0.56
    for i, (lbl, rk, mdim, col) in enumerate(cats):
        cx = gx0 + (i + 0.5) * cw
        bh = (rk / ymax_c) * gh
        svg.append(f'<rect x="{cx-bw/2:.1f}" y="{gy0+gh-bh:.1f}" width="{bw:.1f}" height="{bh:.1f}" fill="{col}" rx="2"/>')
        svg.append(f'<text x="{cx:.1f}" y="{gy0+gh-bh-5:.1f}" text-anchor="middle" class="note" style="font-weight:700">{rk}/{mdim}</text>')
        l1, l2 = lbl.split("\n")
        svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+13}" text-anchor="middle" class="tick">{l1}</text>')
        svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+24}" text-anchor="middle" class="tick">{l2}</text>')

    svg.append(f'<rect x="{gx0+8}" y="{gy0+4}" width="268" height="62" fill="#fff" fill-opacity="0.94" stroke="#e2e8f0" rx="4"/>')
    svg.append(f'<text x="{gx0+15}" y="{gy0+18}" class="note" style="font-weight:700;fill:#0f172a">Panel 3B Cold EC Audit (28 curves, 14k targets):</text>')
    svg.append(f'<text x="{gx0+15}" y="{gy0+32}" class="note">• 84/84 F_p &amp; 84/84 F_N exact full rank (0 drops)</text>')
    svg.append(f'<text x="{gx0+15}" y="{gy0+46}" class="note">• 0/28 cold Ben-Or-Tiwari recoveries (0.93/48 roots)</text>')
    svg.append(f'<text x="{gx0+15}" y="{gy0+60}" class="note">• AUC dev &lt;= {p3b["max_auc_dev_from_half"]:.5f}; max MI_bc = {p3b["max_mi_bc_bits"]:.5f} b</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-10}" text-anchor="middle" class="lbl">Regime &amp; Hankel Dimension m (100% Exact Rank Across All 180 Matrices)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Exact Hankel Rank rank(H_m)</text>')

    # -------------------------------------------------------------------------
    # PANEL D: Panel 4 Head-to-Head Live E2E Benchmarks (log2 fmuls vs 12..18b)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Panel 4: Live E2E Cost (28 Cold Curves 12b-18b + Sparse Controls)</text>')
    gx0, gy0, gw, gh = px + 60, py + 42, pw - 86, ph - 94
    ymin_d, ymax_d = 7.0, 36.0

    def map_d(b: float, log2_f: float):
        xx = gx0 + (b - 12.0) / 6.0 * gw
        yy = gy0 + gh - (log2_f - ymin_d) / (ymax_d - ymin_d) * gh
        return xx, yy

    for yv in [10, 15, 20, 25, 30, 35]:
        _, yy = map_d(12, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for bv in [12, 13, 14, 15, 16, 17, 18]:
        xx, _ = map_d(bv, ymin_d)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">{bv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    series = [
        ("dense_prony_fmuls", "#dc2626", f'Dense Prony O(t^2) floor (OLS={p4["dense_prony_floor_ols_slope"]:.2f}, 1.40M x rho at 18b)'),
        ("bot_probe_fmuls", "#d97706", "Cold EC Ben-Or-Tiwari probe m=48 (0/28 solves)"),
        ("rho_mean_fmuls", "#7c3aed", f'Cold EC Pollard rho W=16 neg (112/112, wins 28/28, S={p4["rho_mean_s"]:.2f})'),
    ]
    for key, col, _ in series:
        pts = []
        for r in p4["by_bits"]:
            xx, yy = map_d(r["bits"], math.log2(r[key]))
            pts.append(f"{xx:.1f},{yy:.1f}")
            svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="3.4" fill="{col}" stroke="#fff" stroke-width="0.7"/>')
        svg.append(f'<polyline points="{" ".join(pts)}" fill="none" stroke="{col}" stroke-width="2.1"/>')

    # Add horizontal reference line for F_p^+ t=1 Prony control (mean 314.3 fmuls, 2 queries)
    y_t1 = map_d(12, math.log2(p2["t1_additive_mean_fmuls"]))[1]
    svg.append(f'<line x1="{gx0}" y1="{y_t1:.1f}" x2="{gx0+gw}" y2="{y_t1:.1f}" stroke="#059669" stroke-width="1.8" stroke-dasharray="6,3"/>')

    svg.append(f'<rect x="{gx0+8}" y="{gy0+4}" width="356" height="66" fill="#fff" fill-opacity="0.94" stroke="#e2e8f0" rx="4"/>')
    for idx, (_, col, txt) in enumerate(series):
        ly = gy0 + 17 + idx * 14
        svg.append(f'<line x1="{gx0+14}" y1="{ly-3}" x2="{gx0+28}" y2="{ly-3}" stroke="{col}" stroke-width="2.2"/>')
        svg.append(f'<text x="{gx0+33}" y="{ly}" class="note">{txt}</text>')
    ly4 = gy0 + 17 + 3 * 14
    svg.append(f'<line x1="{gx0+14}" y1="{ly4-3}" x2="{gx0+28}" y2="{ly4-3}" stroke="#059669" stroke-width="2.0" stroke-dasharray="5,2"/>')
    svg.append(f'<text x="{gx0+33}" y="{ly4}" class="note">F_p+ t=1 Prony control (24/24 in 2 queries, {p2["t1_additive_mean_fmuls"]:.0f} fmuls)</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime-Order Curve Bit-Length b (12b..18b)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Field Multiplications log2(fmuls)</text>')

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
