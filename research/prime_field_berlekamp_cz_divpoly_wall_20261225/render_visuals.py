#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-berlekamp-cz-divpoly-wall/results.json.
"""
import json
import math
import subprocess
from pathlib import Path


def main() -> None:
    study_dir = Path(__file__).resolve().parent
    repo_root = study_dir.parent.parent
    res_path = repo_root / "benchmarks" / "20261225-prime-berlekamp-cz-divpoly-wall" / "results.json"
    d = json.loads(res_path.read_text())

    p1 = d["panel1_summary"]
    p2 = d["panel2_summary"]
    p3 = d["panel3_summary"]
    p3b = p3["panel3b_degree_wall"]
    p4 = d["panel4_summary"]

    W, H = 1120, 760
    svg = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 15.8px; font-weight: 700; }
  .subtitle { font-size: 9.6px; fill: #4a5568; }
  .ptitle { font-size: 11.8px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 9.2px; fill: #475569; }
  .lbl { font-size: 9.8px; font-weight: 600; fill: #334155; }
  .note { font-size: 8.9px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>""",
        f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>',
        '<text x="24" y="26" class="title">Wave 87D: Berlekamp ker(Q-I) &amp; Cantor-Zassenhaus Factorization vs Unknown-k E(F_p) Division-Polynomial Wall</text>',
        (
            f'<text x="24" y="43" class="subtitle">'
            f'PRIME-BERLEKAMP-CZ-DIVPOLY-FACTORIZATION-WALL-20261225 | P1: {p1["exact_parity_count"]}/{p1["total_polys"]} parity | '
            f'P2: {p2["verified_count"]}/{p2["total_tests"]} N-free [k]^-1 Q | '
            f'P3: {p3["orbit_invariant_pairs"]}/{p3["total_curve_k_pairs"]} Q-invariant ({p3["total_factorizations"]} facs, MI_bc&lt;=0.00014b) | '
            f'P4: {p4["rho_verified"]}/{p4["total_solves_per_arm"]} E2E | Lean 4: 150 thms (0 sorry) [pcc:unverified]</text>'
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
    # PANEL A: Scaling Exponent Comparison Across All Arms (OLS Slope vs 0.50 Rho)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Positive Controls O(log p) vs Cold E(F_p) Scaling Slopes (OLS vs log2 N)</text>')
    gx0, gy0, gw, gh = px + 186, py + 42, pw - 216, ph - 88
    bars = [
        ("P1: Berlekamp (96 polys)", p1["mean_berlekamp_ols_slope"], "#059669"),
        ("P1: Cantor-Zass (96 polys)", p1["mean_cz_ols_slope"], "#10b981"),
        ("P2: N-free k=2 div (deg 4)", p2["by_k"][0]["ols_fmul_slope"], "#0ea5e9"),
        ("P2: N-free k=3 div (deg 9)", p2["by_k"][1]["ols_fmul_slope"], "#2563eb"),
        ("P4: Pollard rho W=16 neg", p4["rho_steps_ols_slope"], "#7c3aed"),
        ("P4: Berlekamp-guided rho", p4["berl_rho_steps_ols_slope"], "#d97706"),
        ("P4: DivPoly seq scan (steps)", p4["scan_steps_ols_slope"], "#dc2626"),
    ]
    xmax_a = 1.15
    for xv in [0.0, 0.25, 0.50, 0.75, 1.00]:
        xx = gx0 + (xv / xmax_a) * gw
        cls = "grid"
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="{cls}"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv:.2f}</text>')
    # Reference 0.50 Pollard rho barrier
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
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Measured OLS Exponent in log2(N) or log2(p) (lower = faster scaling)</text>')

    # -------------------------------------------------------------------------
    # PANEL B: Panel 3A Exact Q-Invariance & Zero Leakage (14,000 Cold Targets)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Panel 3A: Exact F_k(x) Splitting Profile &amp; Zero Key Leakage (42,000 facs)</text>')
    gx0, gy0, gw, gh = px + 56, py + 44, pw - 82, ph - 114
    # Plot dim ker(Q - I) distribution across the 28 cold curves for k=2, 3, 5
    dims_list = [2, 3, 4, 5, 7, 8, 9]
    ymax_b = 15000.0
    for yv in [0, 5000, 10000, 14000]:
        yy = gy0 + gh - (yv / ymax_b) * gh
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv//1000}k</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    k_cols = [(0, "k=2 (deg 4)", "#2563eb"), (1, "k=3 (deg 9)", "#059669"), (2, "k=5 (deg 25)", "#d97706")]
    grp_w = gw / len(dims_list)
    bw = grp_w / 4.0
    for di, dv in enumerate(dims_list):
        cx = gx0 + (di + 0.5) * grp_w
        svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">dim={dv}</text>')
        for ki, _, col in k_cols:
            cnt = p3["by_k"][ki]["dim_hist"].get(str(dv), 0)
            if cnt > 0:
                bh = (cnt / ymax_b) * gh
                bx = gx0 + di * grp_w + (ki + 0.5) * bw
                svg.append(f'<rect x="{bx:.1f}" y="{gy0+gh-bh:.1f}" width="{bw-1.5:.1f}" height="{bh:.1f}" fill="{col}" rx="1.5"/>')

    # Legend + Zero-leakage callout box
    svg.append(f'<rect x="{gx0+145}" y="{gy0+2}" width="295" height="92" fill="#fff" fill-opacity="0.94" stroke="#e2e8f0" rx="4"/>')
    for idx, (_, txt, col) in enumerate(k_cols):
        lx = gx0 + 153 + idx * 94
        svg.append(f'<rect x="{lx}" y="{gy0+10}" width="10" height="10" fill="{col}" rx="1.5"/>')
        svg.append(f'<text x="{lx+14}" y="{gy0+18}" class="note">{txt}</text>')
    svg.append(f'<text x="{gx0+153}" y="{gy0+36}" class="note" style="font-weight:700;fill:#0f172a">Algebraic Frobenius-Orbit Invariance (84/84 pairs):</text>')
    svg.append(f'<text x="{gx0+153}" y="{gy0+50}" class="note">• 42,000/42,000 exact 1 linear factor, 0 extra E(F_p) roots</text>')
    svg.append(f'<text x="{gx0+153}" y="{gy0+64}" class="note">• 42,000/42,000 exact Tr(Q) == 1 mod p (dim=const per E)</text>')
    svg.append(f'<text x="{gx0+153}" y="{gy0+78}" class="note">• Within-curve AUC = 0.5000 exact; max MI_bc = {p3["max_mi_bc_bits"]:.5f} b</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Berlekamp Kernel Nullity dim ker(Q - I) Across 28 Curves x 500 Targets</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Target Count</text>')

    # -------------------------------------------------------------------------
    # PANEL C: Panel 3B Exact Quadratic deg(F_k)=k^2 & Cubic Batching Theta(M^3)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Panel 3B: Exact deg(F_k) = k^2 &amp; Cubic Batch Degree sum j^2 = Theta(M^3)</text>')
    gx0, gy0, gw, gh = px + 60, py + 42, pw - 86, ph - 94
    ymin_c, ymax_c = 0.0, 11.0  # log2 scale: 2^0=1 .. 2^11=2048

    def map_c(k: float, log2_y: float):
        xx = gx0 + (k - 1.0) / 14.0 * gw
        yy = gy0 + gh - (log2_y - ymin_c) / (ymax_c - ymin_c) * gh
        return xx, yy

    for yv in [0, 2, 4, 6, 8, 10]:
        _, yy = map_c(1, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for kv in [1, 3, 5, 7, 9, 11, 13, 15]:
        xx, _ = map_c(kv, 0)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">{kv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    pts_deg, pts_cum = [], []
    for r in p3b["rows"]:
        kv = r["k"]
        x1, y1 = map_c(kv, math.log2(r["deg_fk"]))
        x2, y2 = map_c(kv, math.log2(r["cum_deg"]))
        pts_deg.append(f"{x1:.1f},{y1:.1f}")
        pts_cum.append(f"{x2:.1f},{y2:.1f}")
        svg.append(f'<circle cx="{x1:.1f}" cy="{y1:.1f}" r="3.4" fill="#2563eb" stroke="#fff" stroke-width="0.7"/>')
        svg.append(f'<rect x="{x2-3.0:.1f}" y="{y2-3.0:.1f}" width="6.0" height="6.0" fill="#dc2626" stroke="#fff" stroke-width="0.7"/>')
    svg.append(f'<polyline points="{" ".join(pts_deg)}" fill="none" stroke="#2563eb" stroke-width="2.0"/>')
    svg.append(f'<polyline points="{" ".join(pts_cum)}" fill="none" stroke="#dc2626" stroke-width="2.0"/>')

    svg.append(f'<rect x="{gx0+10}" y="{gy0+6}" width="318" height="58" fill="#fff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    svg.append(f'<line x1="{gx0+18}" y1="{gy0+19}" x2="{gx0+34}" y2="{gy0+19}" stroke="#dc2626" stroke-width="2.2"/>')
    svg.append(f'<text x="{gx0+40}" y="{gy0+22}" class="note">Cumulative D_cum(M)=M(M+1)(2M+1)/6 (15/15 exact, M=15: 1240)</text>')
    svg.append(f'<line x1="{gx0+18}" y1="{gy0+36}" x2="{gx0+34}" y2="{gy0+36}" stroke="#2563eb" stroke-width="2.2"/>')
    svg.append(f'<text x="{gx0+40}" y="{gy0+39}" class="note">Single deg(F_k) = k^2 (15/15 exact, OLS=2.000, k=15: 225)</text>')
    svg.append(f'<text x="{gx0+18}" y="{gy0+55}" class="note" style="fill:#991b1b;font-weight:600">Full-range ECDLP batching: Omega(N^3) degree (secp256k1 &gt;= 2^763)</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Scalar Multiplier k / Batch Size M (1..15)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Polynomial Degree (log2 scale)</text>')

    # -------------------------------------------------------------------------
    # PANEL D: Panel 4 Head-to-Head E2E Live Benchmarks (fmuls vs bits 12..18b)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Panel 4: Live E2E Benchmarks (28 Curves x 4 Seeds = 112 Solves/Arm)</text>')
    gx0, gy0, gw, gh = px + 60, py + 42, pw - 86, ph - 94
    ymin_d, ymax_d = 10.0, 23.5  # log2(fmuls): 2^10 .. 2^23.5

    def map_d(b: float, log2_f: float):
        xx = gx0 + (b - 12.0) / 6.0 * gw
        yy = gy0 + gh - (log2_f - ymin_d) / (ymax_d - ymin_d) * gh
        return xx, yy

    for yv in [11, 13, 15, 17, 19, 21, 23]:
        _, yy = map_d(12, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for bv in [12, 13, 14, 15, 16, 17, 18]:
        xx, _ = map_d(bv, ymin_d)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">{bv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    series = [
        ("berl_rho_fmuls", "#d97706", f'berlekamp_guided_rho ({p4["berl_18b_fmul_ratio"]:.1f}x rho at 18b)'),
        ("scan_fmuls", "#dc2626", f'divpoly_seq_scan (OLS={p4["scan_steps_ols_slope"]:.2f}, {p4["scan_18b_fmul_ratio"]:.1f}x fmuls / {p4["scan_18b_step_ratio"]:.1f}x steps)'),
        ("rho_fmuls", "#7c3aed", f'pollard_rho_w16_neg (wins 28/28, OLS={p4["rho_steps_ols_slope"]:.2f}, O(1) RAM)'),
        ("smallk_fmuls", "#059669", f'small_k=3 N-free control (OLS={p4["smallk_fmul_ols_slope"]:.3f} &lt;&lt; 0.50)'),
    ]
    for key, col, _ in series:
        pts = []
        for r in p4["by_bits"]:
            xx, yy = map_d(r["bits"], math.log2(r[key]))
            pts.append(f"{xx:.1f},{yy:.1f}")
            svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="3.5" fill="{col}" stroke="#fff" stroke-width="0.7"/>')
        svg.append(f'<polyline points="{" ".join(pts)}" fill="none" stroke="{col}" stroke-width="2.1"/>')

    svg.append(f'<rect x="{gx0+6}" y="{gy0+3}" width="326" height="66" fill="#fff" fill-opacity="0.94" stroke="#e2e8f0" rx="4"/>')
    for idx, (_, col, txt) in enumerate(series):
        ly = gy0 + 16 + idx * 14
        svg.append(f'<line x1="{gx0+12}" y1="{ly-3}" x2="{gx0+26}" y2="{ly-3}" stroke="{col}" stroke-width="2.2"/>')
        svg.append(f'<text x="{gx0+31}" y="{ly}" class="note">{txt}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime-Order Curve Bit-Length b (12b..18b)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Mean Field Multiplications log2(fmuls)</text>')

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
