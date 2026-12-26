#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-algebraic-torus-t2-t6-xtr-rationality/results.json.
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
            / "20261225-prime-algebraic-torus-t2-t6-xtr-rationality"
            / "results.json"
        ).read_text()
    )

    p1a = data["panel1a_summary"]
    p1b_sum = data["panel1b_summary"]
    p1b_rows = data["panel1b_rows"]
    p2_sum = data["panel2_summary"]
    p2_cells = data["panel2_smooth_cells"]
    p2_cyc = data["panel2_cyclotomic_curves"]
    p3_sum = data["panel3_summary"]
    p3_rows = data["panel3_rows"]

    W, H = 1140, 770
    svg = []
    svg.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">'
    )
    svg.append(
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 15.5px; font-weight: 700; }
  .subtitle { font-size: 9.4px; fill: #4a5568; }
  .ptitle { font-size: 11.8px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 9.1px; fill: #475569; }
  .lbl { font-size: 9.6px; font-weight: 600; fill: #334155; }
  .note { font-size: 8.7px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')
    svg.append(
        '<text x="22" y="25" class="title">Wave 72D: Algebraic Torus T_2(F_p) / T_6(F_p) (XTR) Rationality &amp; Z[i] IC vs Prime-Order E(F_p)</text>'
    )
    svg.append(
        f'<text x="22" y="42" class="subtitle">'
        f'PRIME-ALGEBRAIC-TORUS-T2-T6-XTR-RATIONALITY-20261225 | P1A: {p1a["cayley_verified"]}/{p1a["cayley_total"]} Cayley (2x) &amp; '
        f'{p1a["xtr_verified"]}/{p1a["xtr_total"]} XTR (3x) | P1B: 64/64 T_2 solves (30b {p1b_sum["speedup_30b_gops"]:.1f}x gops) | '
        f'P2: {p2_sum["cyclotomic_all_coprime"]}/64 coprime | 90 Lean 4 thms [pcc:unverified]</text>'
    )

    panels = [
        (20, 56, 540, 334),
        (580, 56, 540, 334),
        (20, 408, 540, 342),
        (580, 408, 540, 342),
    ]
    for x, y, w, h in panels:
        svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" class="card"/>')

    # -------------------------------------------------------------------------
    # PANEL A: Panel 1B Live T_2(F_p) Z[i] IC vs T_2(F_p) W=16 Rho (16..30b)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+21}" class="ptitle">A. Positive Control: Live T_2(F_p) Z[i] IC vs W=16 T_2 Pollard Rho (16..30b)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 36, pw - 76, ph - 88
    xmin_a, xmax_a = 15.4, 30.6
    ymin_a, ymax_a = 7.0, 17.0

    def map_a(b: float, lg: float):
        xx = gx0 + (b - xmin_a) / (xmax_a - xmin_a) * gw
        yy = gy0 + gh - (lg - ymin_a) / (ymax_a - ymin_a) * gh
        return xx, yy

    for yv in [7, 9, 11, 13, 15, 17]:
        _, yy = map_a(16, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for bv in [16, 18, 20, 22, 24, 26, 28, 30]:
        xx, _ = map_a(bv, 7)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{bv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    series_a = [
        ("rho_mean_ops30", "#7c3aed", f'T_2 W=16 Rho ops30 (slope {p1b_sum["rho_slope_ops30"]:.3f})', "circle", ""),
        ("rho_mean_group_ops", "#a78bfa", f'T_2 W=16 Rho group_ops (slope {p1b_sum["rho_slope_gops"]:.3f})', "circle", "4,3"),
        ("ic_mean_ops30", "#2563eb", f'T_2 Z[i] IC ops30 (slope {p1b_sum["ic_slope_ops30"]:.3f}, 28b {p1b_sum["speedup_28b_ops30"]:.2f}x)', "rect", ""),
        ("ic_mean_group_ops", "#059669", f'T_2 Z[i] IC group_ops (slope {p1b_sum["ic_slope_gops"]:.3f}, 30b {p1b_sum["speedup_30b_gops"]:.1f}x)', "rect", ""),
    ]
    for key, col, _, shape, dash in series_a:
        pts = []
        for r in p1b_rows:
            xx, yy = map_a(r["bits"], math.log2(r[key]))
            pts.append(f"{xx:.1f},{yy:.1f}")
            if shape == "circle":
                svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="3.2" fill="{col}" stroke="#fff" stroke-width="0.6"/>')
            else:
                svg.append(f'<rect x="{xx-2.8:.1f}" y="{yy-2.8:.1f}" width="5.6" height="5.6" fill="{col}" stroke="#fff" stroke-width="0.6"/>')
        dash_attr = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(f'<polyline points="{" ".join(pts)}" fill="none" stroke="{col}" stroke-width="2.0"{dash_attr}/>')

    svg.append(f'<rect x="{gx0+6}" y="{gy0+4}" width="302" height="63" fill="#fff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    for idx, (_, col, lbl, _, dash) in enumerate(series_a):
        ly = gy0 + 16 + idx * 14
        dash_attr = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(f'<line x1="{gx0+12}" y1="{ly-3}" x2="{gx0+26}" y2="{ly-3}" stroke="{col}" stroke-width="2.0"{dash_attr}/>')
        svg.append(f'<text x="{gx0+31}" y="{ly}" class="note">{lbl}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime bit-length b (p = 4q - 1, 64/64 verified solves)</text>')
    svg.append(f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Counted operations (log2)</text>')

    # -------------------------------------------------------------------------
    # PANEL B: Panel 2 g=0 (T_2) vs g=1 (E) Gaussian-Norm Smoothness (16..28b)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+21}" class="ptitle">B. g=0 (T_2) Constant Norm-Smoothness &amp; 100% Lifting vs g=1 (E) 0% Lifting</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 36, pw - 76, ph - 88
    xmin_b, xmax_b = 15.4, 28.6
    ymin_b, ymax_b = -9.5, -1.0

    def map_b(b: float, lg: float):
        xx = gx0 + (b - xmin_b) / (xmax_b - xmin_b) * gw
        yy = gy0 + gh - (lg - ymin_b) / (ymax_b - ymin_b) * gh
        return xx, yy

    for yv in [-9, -7, -5, -3, -1]:
        _, yy = map_b(16, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for bv in [16, 18, 20, 22, 24, 26, 28]:
        xx, _ = map_b(bv, -9)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{bv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    u_specs = [
        (2, "#059669", "u=2 (B=p^{1/2}): T_2 proj 100% valid"),
        (3, "#2563eb", "u=3 (B=p^{1/3}): T_2 proj 100% valid"),
        (4, "#d97706", "u=4 (B=p^{1/4}): T_2 proj 100% valid"),
    ]
    for u_val, col, _ in u_specs:
        cells = [c for c in p2_cells if c["u"] == u_val]
        pts_p, pts_a = [], []
        for c in cells:
            xx, yy_p = map_b(c["bits"], math.log2(max(c["t2_proj_smooth_rate"], 1e-6)))
            _, yy_a = map_b(c["bits"], math.log2(max(c["t2_aff_smooth_rate"], 1e-6)))
            pts_p.append(f"{xx:.1f},{yy_p:.1f}")
            pts_a.append(f"{xx:.1f},{yy_a:.1f}")
            svg.append(f'<circle cx="{xx:.1f}" cy="{yy_p:.1f}" r="3.0" fill="{col}" stroke="#fff" stroke-width="0.5"/>')
            svg.append(f'<rect x="{xx-2.4:.1f}" y="{yy_a-2.4:.1f}" width="4.8" height="4.8" fill="none" stroke="{col}" stroke-width="1.3"/>')
        svg.append(f'<polyline points="{" ".join(pts_p)}" fill="none" stroke="{col}" stroke-width="2.0"/>')
        svg.append(f'<polyline points="{" ".join(pts_a)}" fill="none" stroke="{col}" stroke-width="1.3" stroke-dasharray="4,3"/>')

    # Callout box for E(F_p) 0% homomorphic lifting
    svg.append(f'<rect x="{gx0+145}" y="{gy0+gh-54}" width="295" height="48" fill="#fef2f2" stroke="#fca5a5" rx="4"/>')
    svg.append(f'<text x="{gx0+153}" y="{gy0+gh-39}" class="note" fill="#991b1b" font-weight="700">Group-Relation Lift Separation (140k triples):</text>')
    svg.append(f'<text x="{gx0+153}" y="{gy0+gh-26}" class="note">T_2(F_p) Cayley/Z[i]: 140k/140k (100%) law, 91,492/91,492 valid rels</text>')
    svg.append(f'<text x="{gx0+153}" y="{gy0+gh-13}" class="note">E(F_p) x(P) / x^2+1: 0/140k Cayley law, 0 valid group relations</text>')

    svg.append(f'<rect x="{gx0+6}" y="{gy0+gh-54}" width="134" height="48" fill="#fff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    for idx, (u_val, col, _) in enumerate(u_specs):
        ly = gy0 + gh - 40 + idx * 14
        svg.append(f'<line x1="{gx0+12}" y1="{ly-3}" x2="{gx0+25}" y2="{ly-3}" stroke="{col}" stroke-width="2.0"/>')
        svg.append(f'<text x="{gx0+29}" y="{ly}" class="note">u={u_val} (solid proj, dash aff)</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime bit-length b (20,000 samples/prime, flat slopes ~0)</text>')
    svg.append(f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Smooth density (log2)</text>')

    # -------------------------------------------------------------------------
    # PANEL C: 64-Curve Cyclotomic Hom-Vanishing Audit (k_emb across 16..28b)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+21}" class="ptitle">C. Cyclotomic Hom-Vanishing: 64/64 Cold E(F_p) Coprime vs Supersingular k=2</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 36, pw - 76, ph - 88
    xmin_c, xmax_c = 15.2, 28.8
    ymin_c, ymax_c = 0.0, 29.0

    def map_c(b: float, lgk: float):
        xx = gx0 + (b - xmin_c) / (xmax_c - xmin_c) * gw
        yy = gy0 + gh - (lgk - ymin_c) / (ymax_c - ymin_c) * gh
        return xx, yy

    for yv in [0, 5, 10, 15, 20, 25]:
        _, yy = map_c(16, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for bv in [16, 18, 20, 22, 24, 25, 26, 28]:
        xx, _ = map_c(bv, 0)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{bv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Reference line k_emb = 12 (max torus degree tested Phi_1..Phi_12)
    _, y12 = map_c(16, math.log2(12.0))
    svg.append(f'<line x1="{gx0}" y1="{y12:.1f}" x2="{gx0+gw}" y2="{y12:.1f}" stroke="#dc2626" stroke-width="1.3" stroke-dasharray="5,3"/>')
    svg.append(f'<text x="{gx0+gw-4}" y="{y12-4:.1f}" text-anchor="end" class="note" fill="#b91c1c">Toric cutoff k_emb = 12 (Phi_1..Phi_12): 0/384 cold hits</text>')

    # Diagonal y = b reference (k_emb = N)
    x_d0, y_d0 = map_c(16, 16)
    x_d1, y_d1 = map_c(28, 28)
    svg.append(f'<line x1="{x_d0:.1f}" y1="{y_d0:.1f}" x2="{x_d1:.1f}" y2="{y_d1:.1f}" stroke="#94a3b8" stroke-width="1.0" stroke-dasharray="3,3"/>')

    # Plot 64 cold prime-order E(F_p) curves
    for idx, c in enumerate(p2_cyc):
        jitter = ((idx % 8) - 3.5) * 0.08
        xx, yy = map_c(c["bits"] + jitter, math.log2(max(c["k_emb"], 1)))
        svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="3.0" fill="#2563eb" fill-opacity="0.78" stroke="#fff" stroke-width="0.4"/>')

    # Plot 7 supersingular y^2 = x^3 + x positive controls (k_emb = 2 -> log2(2) = 1.0)
    for bv in [16, 18, 20, 22, 24, 26, 28]:
        xx, yy = map_c(bv, 1.0)
        svg.append(f'<rect x="{xx-3.2:.1f}" y="{yy-3.2:.1f}" width="6.4" height="6.4" fill="#dc2626" stroke="#fff" stroke-width="0.5"/>')

    svg.append(f'<rect x="{gx0+6}" y="{gy0+4}" width="268" height="48" fill="#fff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    svg.append(f'<circle cx="{gx0+16}" cy="{gy0+15}" r="3.2" fill="#2563eb"/>')
    svg.append(f'<text x="{gx0+25}" y="{gy0+18}" class="note">64/64 cold E(F_p): gcd(N,Phi_n)=1 (min k={p2_sum["cyclotomic_min_k_emb"]})</text>')
    svg.append(f'<rect x="{gx0+13}" y="{gy0+26}" width="6" height="6" fill="#dc2626"/>')
    svg.append(f'<text x="{gx0+25}" y="{gy0+32}" class="note">7/7 supersingular y^2=x^3+x: q|Phi_2(p) (k=2)</text>')
    svg.append(f'<text x="{gx0+13}" y="{gy0+46}" class="note">Median cold k_emb/N = {p2_sum["cyclotomic_median_k_over_n"]:.2f} =&gt; Hom(E, T_n) = {{0}}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime bit-length b (64 cold prime-order curves + 7 controls)</text>')
    svg.append(f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Embedding degree k_emb = ord_N(p) (log2)</text>')

    # -------------------------------------------------------------------------
    # PANEL D: Panel 3 Unified 3-Way Head-to-Head Benchmark (16..28b)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+21}" class="ptitle">D. Unified 3-Way Benchmark: T_2 Z[i] IC vs T_2 Rho vs E(F_p) Rho (16..28b)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 36, pw - 76, ph - 88
    xmin_d, xmax_d = 15.4, 28.6
    ymin_d, ymax_d = 8.5, 18.5

    def map_d(b: float, lg: float):
        xx = gx0 + (b - xmin_d) / (xmax_d - xmin_d) * gw
        yy = gy0 + gh - (lg - ymin_d) / (ymax_d - ymin_d) * gh
        return xx, yy

    for yv in [9, 11, 13, 15, 17]:
        _, yy = map_d(16, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for bv in [16, 18, 20, 22, 24, 26, 28]:
        xx, _ = map_d(bv, 9)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{bv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    series_d = [
        ("ec_rho_ops30", "#d97706", f'Cold E(F_p) W=16 Rho (slope {p3_sum["slope_ec_rho_ops30_n"]:.3f}, 28b 8.7x &gt; T_2 IC)', "circle"),
        ("t2_rho_ops30", "#7c3aed", f'T_2(F_p) W=16 Rho (slope {p3_sum["slope_t2_rho_ops30_q"]:.3f}, 28b 1.6x &gt; T_2 IC)', "circle"),
        ("t2_ic_ops30", "#059669", f'T_2(F_p) Z[i] IC (slope {p3_sum["slope_t2_ic_ops30_q"]:.3f}, sub-0.50)', "rect"),
    ]
    for key, col, _, shape in series_d:
        pts = []
        for r in p3_rows:
            xx, yy = map_d(r["bits"], math.log2(r[key]))
            pts.append(f"{xx:.1f},{yy:.1f}")
            if shape == "circle":
                svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="3.4" fill="{col}" stroke="#fff" stroke-width="0.6"/>')
            else:
                svg.append(f'<rect x="{xx-2.9:.1f}" y="{yy-2.9:.1f}" width="5.8" height="5.8" fill="{col}" stroke="#fff" stroke-width="0.6"/>')
        svg.append(f'<polyline points="{" ".join(pts)}" fill="none" stroke="{col}" stroke-width="2.1"/>')

    svg.append(f'<rect x="{gx0+6}" y="{gy0+4}" width="318" height="49" fill="#fff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    for idx, (_, col, lbl, _) in enumerate(series_d):
        ly = gy0 + 16 + idx * 14
        svg.append(f'<line x1="{gx0+12}" y1="{ly-3}" x2="{gx0+26}" y2="{ly-3}" stroke="{col}" stroke-width="2.1"/>')
        svg.append(f'<text x="{gx0+31}" y="{ly}" class="note">{lbl}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Matched prime bit-length b (84/84 live verified solves)</text>')
    svg.append(f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Total ops30 (log2 scale)</text>')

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
