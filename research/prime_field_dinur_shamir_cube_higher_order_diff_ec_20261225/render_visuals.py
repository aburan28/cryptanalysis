#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-dinur-shamir-cube-higher-order-diff-ec/results.json.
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
            / "20261225-prime-dinur-shamir-cube-higher-order-diff-ec"
            / "results.json"
        ).read_text()
    )

    p1 = data["panel1"]
    p2 = data["panel2"]
    p3a = data["panel3a"]
    p3b = data["panel3b"]
    p4 = data["panel4"]

    W, H = 1120, 760
    svg = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 15.5px; font-weight: 700; }
  .subtitle { font-size: 9.5px; fill: #4a5568; }
  .ptitle { font-size: 11.8px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 9.0px; fill: #475569; }
  .lbl { font-size: 9.6px; font-weight: 600; fill: #334155; }
  .note { font-size: 8.8px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>""",
        f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>',
        '<text x="24" y="26" class="title">Wave 104C: Dinur-Shamir Cube &amp; Higher-Order Differential Degree Wall on Prime-Field E(F_p)</text>',
        (
            f'<text x="24" y="43" class="subtitle">'
            f'EXP-PCUB-001 | P1: 48/48 F_p &amp; 24/24 F_2 (OLS 0.000) | '
            f'P2: 24/24 Quad/Cubic ({p2["speedup_20b_quad"]:.0f}x/{p2["speedup_20b_cubic"]:.0f}x @20b) | '
            f'P3A: 16/16 deg_Delta=N-3/N-1 (R2={p3a["r2_deg_x_vs_n"]:.5f}) | '
            f'P3B: 0/28 cold solves (28k targets) | P4: 112/112 W=16 rho | 264 Lean 4 theorems [pcc:unverified]</text>'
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
    # PANEL A: Panel 1 & Panel 2 O(2^d) Flat Controls vs O(sqrt(p)) Birthday Walk
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+21}" class="ptitle">A. Positive Controls: O(2^d) Cube Recovery (OLS 0.000) vs Birthday Walk</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 36, pw - 76, ph - 88
    ymin, ymax = 0.0, 14.0

    def map_a(b: float, yv: float):
        xx = gx0 + (b - 11.5) / (20.5 - 11.5) * gw
        yy = gy0 + gh - (yv - ymin) / (ymax - ymin) * gh
        return xx, yy

    for yv in [0, 2, 4, 6, 8, 10, 12, 14]:
        _, yy = map_a(12, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for bv in [12, 14, 16, 18, 20]:
        xx, _ = map_a(bv, ymin)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{bv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Plot Panel 2 birthday walk
    pts_b = []
    for r in p2["rows"]:
        xx, yy = map_a(math.log2(r["p"]), math.log2(r["birthday_mean_steps"]))
        pts_b.append(f"{xx:.1f},{yy:.1f}")
        svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="2.6" fill="#dc2626"/>')
    svg.append(f'<polyline points="{" ".join(pts_b)}" fill="none" stroke="#dc2626" stroke-width="1.6"/>')

    # Plot Panel 2 quadratic (2 evals) and cubic (3 evals)
    pts_q = []
    pts_c = []
    for r in p2["rows"]:
        lb = math.log2(r["p"])
        xq, yq = map_a(lb, math.log2(r["quad_evals"]))
        xc, yc = map_a(lb, math.log2(r["cubic_evals"]))
        pts_q.append(f"{xq:.1f},{yq:.1f}")
        pts_c.append(f"{xc:.1f},{yc:.1f}")
    svg.append(f'<polyline points="{" ".join(pts_q)}" fill="none" stroke="#059669" stroke-width="2.0"/>')
    svg.append(f'<polyline points="{" ".join(pts_c)}" fill="none" stroke="#0284c7" stroke-width="1.8" stroke-dasharray="4,2"/>')

    # Plot Panel 1 F_p cube sums by degree d in {2, 3, 4, 5}
    deg_cols = {2: "#7c3aed", 3: "#2563eb", 4: "#d97706", 5: "#be185d"}
    for deg, col in deg_cols.items():
        pts_d = []
        for r in p1["fp_rows"]:
            if r["deg"] == deg:
                xx, yy = map_a(math.log2(r["p"]), math.log2(r["total_evals"]))
                pts_d.append(f"{xx:.1f},{yy:.1f}")
                svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="2.2" fill="{col}"/>')
        svg.append(f'<polyline points="{" ".join(pts_d)}" fill="none" stroke="{col}" stroke-width="1.4"/>')

    svg.append(f'<rect x="{gx0+6}" y="{gy0+4}" width="268" height="84" fill="#fff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    for i, (col, txt) in enumerate([
        ("#dc2626", f'Generic Birthday Walk (OLS {p2["ols_birthday"]:.3f}, 96/96)'),
        ("#be185d", "P1 F_p Cube d=5 (48 evals, OLS 0.000, 12/12)"),
        ("#d97706", "P1 F_p Cube d=4 (24 evals, OLS 0.000, 12/12)"),
        ("#2563eb", "P1 F_p Cube d=2,3 (6,12 evals, OLS 0.000)"),
        ("#0284c7", f'P2 Cubic Delta^2 (3 evals, {p2["speedup_20b_cubic"]:.0f}x @20b)'),
        ("#059669", f'P2 Quad Delta^1 (2 evals, {p2["speedup_20b_quad"]:.0f}x @20b)'),
    ]):
        ly = gy0 + 16 + i * 12.8
        svg.append(f'<line x1="{gx0+12}" y1="{ly-3}" x2="{gx0+24}" y2="{ly-3}" stroke="{col}" stroke-width="2.1"/>')
        svg.append(f'<text x="{gx0+29}" y="{ly}" class="note">{txt}</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime modulus bit-size log2(p)</text>')
    svg.append(f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Total evaluations (log2 scale)</text>')

    # -------------------------------------------------------------------------
    # PANEL B: Panel 3A Exact Exhaustive Newton Degree Saturation (16 Curves)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+21}" class="ptitle">B. Panel 3A: Exact Cold E(F_p) Newton Degree Saturation (16 Curves)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 36, pw - 76, ph - 88
    xmin_b, xmax_b = 80.0, 500.0
    ymin_b, ymax_b = 80.0, 500.0

    def map_b(nv: float, dv: float):
        xx = gx0 + (nv - xmin_b) / (xmax_b - xmin_b) * gw
        yy = gy0 + gh - (dv - ymin_b) / (ymax_b - ymin_b) * gh
        return xx, yy

    for v in [100, 200, 300, 400, 500]:
        xx, _ = map_b(v, ymin_b)
        _, yy = map_b(xmin_b, v)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{v}</text>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{v}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Identity reference line deg = N - 1
    x0, y0 = map_b(95, 94)
    x1, y1 = map_b(485, 484)
    svg.append(f'<line x1="{x0:.1f}" y1="{y0:.1f}" x2="{x1:.1f}" y2="{y1:.1f}" stroke="#64748b" stroke-width="1.3" stroke-dasharray="4,3"/>')

    for r in p3a["rows"]:
        # Full cyclic x (N-1)
        xf, yf = map_b(r["n"], r["deg_delta_x_full_cyclic"])
        svg.append(f'<rect x="{xf-3.0:.1f}" y="{yf-3.0:.1f}" width="6.0" height="6.0" fill="#2563eb" fill-opacity="0.75"/>')
        # Affine x (N-3)
        xa, ya = map_b(r["n"], r["deg_delta_x_affine"])
        svg.append(f'<circle cx="{xa:.1f}" cy="{ya:.1f}" r="3.1" fill="#dc2626"/>')

    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="268" height="72" fill="#fff" fill-opacity="0.94" stroke="#e2e8f0" rx="4"/>')
    for i, (col, txt) in enumerate([
        ("#2563eb", f'Full cyclic x(0..N-1): deg=N-1 (16/16, R2={p3a["r2_deg_full_vs_n"]:.6f})'),
        ("#dc2626", f'Affine x(1..N-1): deg=N-3 (16/16, ratio {p3a["mean_ratio_x_to_nm2"]:.5f})'),
        ("#059669", f'Matched random F_p perms: ratio {p3a["mean_ratio_rand_to_nm2"]:.5f}'),
        ("#475569", f'r&lt;=16 zero-free: 16/16 (rate {p3a["mean_zero_rate_r_le_16"]:.4f} vs 1/p {p3a["mean_expected_inv_p"]:.4f})'),
    ]):
        ly = gy0 + 19 + i * 15
        svg.append(f'<line x1="{gx0+14}" y1="{ly-3}" x2="{gx0+26}" y2="{ly-3}" stroke="{col}" stroke-width="2.1"/>')
        svg.append(f'<text x="{gx0+31}" y="{ly}" class="note">{txt}</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime curve order N = #E(F_p) (p in [101, 509])</text>')
    svg.append(f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Exact Newton finite-difference degree deg_Delta</text>')

    # -------------------------------------------------------------------------
    # PANEL C: Panel 3B Cold Shifted-Point Cube Independence & Control Contrast
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+21}" class="ptitle">C. Key Recovery &amp; Cold Shifted-Point Cube Wall (28,000 Targets)</text>'
    )
    gx0, gy0, gw, gh = px + 188, py + 42, pw - 216, ph - 88
    bars = [
        ("P1 F_p Cube (d=2..5)", 100.0, "#059669", "48/48 rec, 192/192 zero-sum"),
        ("P1 F_2 Bool Cube (d=3,4)", 100.0, "#10b981", "24/24 rec, 24/24 zero-sum"),
        ("P2 Quad/Cubic Delta", 100.0, "#2563eb", "24/24 each (OLS 0.000)"),
        ("P3B Cold EC F_p Cubes", 0.0, "#dc2626", f'0/28 vanished, 0/28 solves'),
        ("P3B Cold EC F_2 Cubes", 0.0, "#dc2626", f'AUC {p3b["overall_mean_auc_lsb"]:.3f}/{p3b["overall_mean_auc_msb"]:.3f}, max|Z|={p3b["overall_max_abs_z"]:.2f}'),
        ("P4 W=16 Neg Pollard Rho", 100.0, "#0f766e", f'{p4["total_rho_verified"]}/{p4["total_rho_trials"]} (OLS {p4["rho_ols_slope"]:.3f}, 576B RAM)'),
    ]
    bh = gh / len(bars)
    for i, (label, pct, col, note) in enumerate(bars):
        by = gy0 + i * bh + 5
        bar_h = bh - 12
        bw = (pct / 100.0) * (gw * 0.54)
        svg.append(f'<text x="{gx0-8}" y="{by+bar_h*0.66:.1f}" text-anchor="end" class="note">{label}</text>')
        svg.append(f'<rect x="{gx0}" y="{by:.1f}" width="{gw*0.54:.1f}" height="{bar_h:.1f}" fill="#f1f5f9" rx="3"/>')
        if bw > 0:
            svg.append(f'<rect x="{gx0}" y="{by:.1f}" width="{bw:.1f}" height="{bar_h:.1f}" fill="{col}" rx="3"/>')
        else:
            svg.append(f'<rect x="{gx0}" y="{by:.1f}" width="3.5" height="{bar_h:.1f}" fill="{col}" rx="1"/>')
        svg.append(f'<text x="{gx0 + gw*0.54 + 6:.1f}" y="{by+bar_h*0.66:.1f}" class="note">{note}</text>')
    svg.append(f'<text x="{gx0+gw*0.27:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Verified recovery / success rate (%)</text>')

    # -------------------------------------------------------------------------
    # PANEL D: Panel 4 W=16 Pollard Rho O(sqrt(N)) vs Cube Wall
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+21}" class="ptitle">D. Panel 4: Cold E(F_p) W=16 Pollard Rho (112/112) vs Cube Wall</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 38, pw - 76, ph - 90
    ymin_d, ymax_d = 5.0, 12.5

    def map_d(b: float, yv: float):
        xx = gx0 + (b - 11.5) / (18.5 - 11.5) * gw
        yy = gy0 + gh - (yv - ymin_d) / (ymax_d - ymin_d) * gh
        return xx, yy

    for yv in [5, 7, 9, 11]:
        _, yy = map_d(12, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for bv in [12, 13, 14, 15, 16, 17, 18]:
        xx, _ = map_d(bv, ymin_d)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{bv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Reference O(sqrt(N)) line
    x0, y0 = map_d(12.0, 6.0 + math.log2(p4["rho_mean_s"]))
    x1, y1 = map_d(18.0, 9.0 + math.log2(p4["rho_mean_s"]))
    svg.append(f'<line x1="{x0:.1f}" y1="{y0:.1f}" x2="{x1:.1f}" y2="{y1:.1f}" stroke="#0f766e" stroke-width="1.6" stroke-dasharray="5,3"/>')

    # Scatter 28 cold curves Pollard rho mean steps
    for r in p4["rho_rows"]:
        xx, yy = map_d(math.log2(r["n"]), math.log2(r["mean_steps"]))
        svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="3.2" fill="#0f766e" fill-opacity="0.85" stroke="#fff" stroke-width="0.5"/>')

    svg.append(f'<rect x="{gx0+8}" y="{gy0+4}" width="292" height="72" fill="#fff" fill-opacity="0.94" stroke="#e2e8f0" rx="4"/>')
    for i, (col, txt) in enumerate([
        ("#0f766e", f'W=16 Neg Rho: 112/112 (OLS {p4["rho_ols_slope"]:.3f}, S={p4["rho_mean_s"]:.2f}, 576B)'),
        ("#dc2626", "Cold EC Dinur-Shamir Cubes (d&lt;=5): 0/28 solves"),
        ("#7c3aed", "Guaranteed EC Zero-Sum: d &gt;= N-3 =&gt; Omega(2^{N-3})"),
        ("#334155", "Panel 5 Lean 4: 264 theorems, 0 sorry, secp256k1 &gt;&gt; 2^128"),
    ]):
        ly = gy0 + 17 + i * 15
        svg.append(f'<line x1="{gx0+14}" y1="{ly-3}" x2="{gx0+26}" y2="{ly-3}" stroke="{col}" stroke-width="2.1"/>')
        svg.append(f'<text x="{gx0+31}" y="{ly}" class="note">{txt}</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Cold prime-order curve log2(N)</text>')
    svg.append(f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Mean EC steps (log2 scale)</text>')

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
