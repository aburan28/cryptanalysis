#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-jacobi-theta-riemann-quadratic/results.json.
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
    res_path = (
        repo_root
        / "benchmarks"
        / "20261225-prime-jacobi-theta-riemann-quadratic"
        / "results.json"
    )
    data = json.loads(res_path.read_text())

    p1_rows = [r for r in data["panel1_rows"] if r["cofactor"] == 8]
    p1_sum = data["panel1_summary"]
    p2_sum = data["panel2_summary"]
    p3a = data["panel3a_s3_elimination"]
    p3b = data["panel3b_smoothness_energy"]
    p3c_sum = data["panel3c_summary"]
    p3c_rows = data["panel3c_rows"]

    W, H = 1120, 760
    svg = []
    svg.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">'
    )
    svg.append(
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 16px; font-weight: 700; }
  .subtitle { font-size: 9.6px; fill: #475569; }
  .ptitle { font-size: 12px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 9px; fill: #475569; }
  .lbl { font-size: 9.6px; font-weight: 600; fill: #334155; }
  .note { font-size: 8.7px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')

    svg.append(
        '<text x="24" y="27" class="title">Wave 75D: Level-2/4 Jacobi Theta in P^3, Hadamard H_4, Riemann Quadrics &amp; 2-Isogenies vs Prime E(F_p) ECDLP</text>'
    )
    svg.append(
        f'<text x="24" y="44" class="subtitle">'
        f'PRIME-JACOBI-THETA-RIEMANN-QUADRATIC-RELATIONS-20261225 | P1: 18 h=8 + 9 h=4 curves (12..20b), 100% exact | '
        f'P2: 3,600/3,600 phi_2 (8 fmul, 0 finv) | P3B: 34,314 pts/proj | P3C: 140/140 verified | Lean 4: 128 thms [pcc:unverified]</text>'
    )

    panels = [
        (20, 56, 530, 328),
        (570, 56, 530, 328),
        (20, 402, 530, 338),
        (570, 402, 530, 338),
    ]
    for x, y, w, h in panels:
        svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" class="card"/>')

    def poly_path(pts, color, width="1.9", dash=""):
        d = " ".join(f"{'M' if i == 0 else 'L'}{x:.1f},{y:.1f}" for i, (x, y) in enumerate(pts))
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(f'<path d="{d}" fill="none" stroke="{color}" stroke-width="{width}"{da}/>')

    # -------------------------------------------------------------------------
    # PANEL A: Positive Control A — Differential Ladder Cost (12b..20b)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Positive Control A: Scalar-Mul Cost (12b..20b, 360/360 Verified)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 40, pw - 78, ph - 88
    xmin, xmax = 11.6, 20.4
    ymin, ymax = 0.0, 820.0

    def map_a(bx: float, val: float):
        xx = gx0 + (bx - xmin) / (xmax - xmin) * gw
        yy = gy0 + gh - (val - ymin) / (ymax - ymin) * gh
        return xx, yy

    for yv in [0, 200, 400, 600, 800]:
        _, yy = map_a(12, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}</text>')
    for xv in [12, 14, 16, 18, 20]:
        xx, _ = map_a(xv, 0)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Group means by bit-length
    bits_list = sorted({r["bits"] for r in p1_rows})
    th_pts, pw_pts, aw_pts = [], [], []
    for b in bits_list:
        sub = [r for r in p1_rows if r["bits"] == b]
        th_m = sum(r["theta_fmul"] for r in sub) / len(sub)
        pw_m = sum(r["proj_fmul"] for r in sub) / len(sub)
        aw_m = sum(r["aff_ops30"] for r in sub) / len(sub)
        th_pts.append(map_a(b, th_m))
        pw_pts.append(map_a(b, pw_m))
        aw_pts.append(map_a(b, aw_m))

    poly_path(aw_pts, "#dc2626", "2.1")
    poly_path(pw_pts, "#2563eb", "2.1")
    poly_path(th_pts, "#059669", "2.3")
    for x, y in aw_pts:
        svg.append(f'<rect x="{x-3:.1f}" y="{y-3:.1f}" width="6" height="6" fill="#dc2626"/>')
    for x, y in pw_pts:
        svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.2" fill="#2563eb"/>')
    for x, y in th_pts:
        svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.6" fill="#059669" stroke="#fff" stroke-width="0.7"/>')

    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="278" height="58" fill="#ffffff" fill-opacity="0.94" stroke="#e2e8f0" rx="4"/>')
    svg.append(f'<rect x="{gx0+14}" y="{gy0+15}" width="6" height="6" fill="#dc2626"/>')
    svg.append(f'<text x="{gx0+26}" y="{gy0+21}" class="note">Affine Weierstrass ops30 ({p1_sum["mean_ops30_speedup_vs_aff"]:.2f}x slower)</text>')
    svg.append(f'<circle cx="{gx0+17}" cy="{gy0+34}" r="3.2" fill="#2563eb"/>')
    svg.append(f'<text x="{gx0+26}" y="{gy0+37}" class="note">Projective Jacobian Weier. fmul ({p1_sum["mean_fmul_speedup_vs_proj"]:.2f}x slower)</text>')
    svg.append(f'<circle cx="{gx0+17}" cy="{gy0+50}" r="3.4" fill="#059669"/>')
    svg.append(f'<text x="{gx0+26}" y="{gy0+53}" class="note">Level-2 Theta H_2 Ladder fmul (0 finv, {p1_sum["mean_wall_speedup_vs_proj"]:.2f}x wall)</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime field bit-length b (h=8 theta curves)</text>')
    svg.append(f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Mean field ops per scalar mul</text>')

    # -------------------------------------------------------------------------
    # PANEL B: P^3 Quadric System vs Semaev S_3 Macaulay Inflation & phi_2 Box
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. P^3 Riemann Quadrics vs Semaev S_3 Elimination (Zero Degree Drop)</text>'
    )
    gx0, gy0, gw, gh = px + 62, py + 40, pw - 84, ph - 120
    mac = p3a["macaulay_dims"]
    max_log = math.log10(6000.0)

    def map_by(val: float):
        return gy0 + gh - math.log10(max(1.0, val)) / max_log * gh

    for yv in [10, 100, 1000, 5000]:
        yy = map_by(yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    step_x = gw / len(mac)
    for idx, m in enumerate(mac):
        cx = gx0 + (idx + 0.5) * step_x
        y9 = map_by(m["p3_9vars"])
        y3 = map_by(m["s3_3vars"])
        svg.append(f'<rect x="{cx-24:.1f}" y="{y9:.1f}" width="21" height="{gy0+gh-y9:.1f}" fill="#dc2626" fill-opacity="0.86" rx="2"/>')
        svg.append(f'<rect x="{cx+3:.1f}" y="{y3:.1f}" width="21" height="{gy0+gh-y3:.1f}" fill="#0f766e" fill-opacity="0.86" rx="2"/>')
        svg.append(f'<text x="{cx-13.5:.1f}" y="{y9-4:.1f}" text-anchor="middle" class="tick" style="fill:#991b1b;font-weight:700">{m["p3_9vars"]}</text>')
        svg.append(f'<text x="{cx+13.5:.1f}" y="{y3-4:.1f}" text-anchor="middle" class="tick" style="fill:#0f766e;font-weight:700">{m["s3_3vars"]}</text>')
        svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">d={m["deg"]} ({m["inflation_ratio"]:.1f}x)</text>')

    # Legend + Control B summary strip below bars
    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="216" height="36" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    svg.append(f'<rect x="{gx0+14}" y="{gy0+13}" width="10" height="8" fill="#dc2626"/>')
    svg.append(f'<text x="{gx0+28}" y="{gy0+20}" class="note">P^3 affine quadric system (9 vars)</text>')
    svg.append(f'<rect x="{gx0+14}" y="{gy0+27}" width="10" height="8" fill="#0f766e"/>')
    svg.append(f'<text x="{gx0+28}" y="{gy0+34}" class="note">Eliminated Semaev S_3 (3 vars, deg 4)</text>')

    svg.append(f'<rect x="{px+16}" y="{py+ph-56}" width="{pw-32}" height="44" fill="#f1f5f9" stroke="#cbd5e1" rx="4"/>')
    svg.append(
        f'<text x="{px+24}" y="{py+ph-39}" class="note" style="font-weight:700">'
        f'Control B (phi_2 2-Isogeny): {p2_sum["phi2_curve_ok"]}/{p2_sum["phi2_curve_total"]} exact (8 fmul, 0 finv), '
        f'{p2_sum["codomain_order_match_curves"]}/18 #E\'==#E, ker=2</text>'
    )
    svg.append(
        f'<text x="{px+24}" y="{py+ph-22}" class="note">'
        f'Cofactor Leak: {p2_sum["full_curve_leak_ok"]}/{p2_sum["full_curve_leak_total"]} full-curve k mod h vs 0.000 bits on cleared prime G | '
        f'Bezout: 512 vs 4 (128x)</text>'
    )
    svg.append(f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Macaulay monomials (log10)</text>')

    # -------------------------------------------------------------------------
    # PANEL C: Panel 3B Smoothness Z-Score, Energy Ratio & S_3 Yield (5 Projections)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Coordinate Null Audit ({p3b["points_per_projection"]:,} Distinct Prime-Subgroup Pts/Proj)</text>'
    )
    gx0, gy0, gw, gh = px + 146, py + 46, pw - 170, ph - 96
    projs = p3b["projections"]
    # Plot Z-score on [-2.5, +2.5] with ±2 sigma dashed bounds, and annotate E(B)/E_null & S_3 yield!
    zmin, zmax = -2.5, 2.5

    def map_cx(z: float):
        return gx0 + (z - zmin) / (zmax - zmin) * gw

    for zv in [-2.0, -1.0, 0.0, 1.0, 2.0]:
        xx = map_cx(zv)
        col = "#dc2626" if abs(zv) == 2.0 else ("#334155" if zv == 0.0 else "#cbd5e1")
        dash = "4,3" if zv != 0.0 else ""
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" stroke="{col}" stroke-width="1.1"{da}/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{zv:+.0f}σ</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    labels_c = {
        "weierstrass_x": "Weierstrass x_W",
        "jacobi_x": "Jacobi X/Z",
        "jacobi_y": "Jacobi Y/Z",
        "theta_0_over_3": "Theta th00/th11",
        "hadamard_h4_0_over_3": "H_4-Dual (H4 th)0/3",
    }
    cols_c = ["#0f766e", "#2563eb", "#7c3aed", "#d97706", "#dc2626"]
    row_h = gh / len(projs)
    for idx, pr in enumerate(projs):
        yy = gy0 + (idx + 0.5) * row_h
        col = cols_c[idx]
        zx = map_cx(pr["z_score"])
        z0 = map_cx(0.0)
        bx = min(zx, z0)
        bw = max(2.0, abs(zx - z0))
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="note" style="font-weight:600">{esc(labels_c[pr["name"]])}</text>')
        svg.append(f'<rect x="{bx:.1f}" y="{yy-8:.1f}" width="{bw:.1f}" height="16" fill="{col}" fill-opacity="0.82" rx="3"/>')
        svg.append(f'<circle cx="{zx:.1f}" cy="{yy:.1f}" r="4.0" fill="{col}" stroke="#fff" stroke-width="0.8"/>')
        info = f'Z={pr["z_score"]:+.2f} | E={pr["mean_energy_ratio"]:.3f}x | S3={pr["s3_yield_ratio_vs_weier"]:.3f}x'
        svg.append(f'<text x="{gx0+gw-4:.1f}" y="{yy-12:.1f}" text-anchor="end" class="tick" style="fill:#334155">{esc(info)}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Factor-base hit Z-score vs |B|/p (max |Z|={p3b["max_abs_z"]:.2f} &lt; 2σ; all null)</text>')

    # -------------------------------------------------------------------------
    # PANEL D: Panel 3C Live ECDLP Scaling (12b..18b, 140/140 Verified)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Live ECDLP Benchmarks (12b..18b, 140/140 Verified [k]G==Q)</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 40, pw - 80, ph - 88
    xmin_d, xmax_d = 8.0, 15.0
    ymin_d, ymax_d = 8.0, 22.0

    def map_d(lx: float, ly: float):
        xx = gx0 + (lx - xmin_d) / (xmax_d - xmin_d) * gw
        yy = gy0 + gh - (ly - ymin_d) / (ymax_d - ymin_d) * gh
        return xx, yy

    for yv in [8, 11, 14, 17, 20]:
        _, yy = map_d(9, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [8, 10, 12, 14]:
        xx, _ = map_d(xv, ymin_d)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">2^{xv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    series = [
        ("ic_t_ops30", "theta_m2_ic", "Theta m=2 IC (Wiedemann)", "#dc2626"),
        ("ic_w_ops30", "weier_m2_ic", "Weier. m=2 IC (Wiedemann)", "#d97706"),
        ("rho_t_ops30", "theta_neg_rho_w16", "Theta/Jacobi <-1>-rho W=16", "#2563eb"),
        ("rho_w_ops30", "weier_neg_rho_w16", "Weierstrass <-1>-rho W=16", "#059669"),
    ]
    ols_ops30 = p3c_sum["ols_ops30"]
    for row_key, ols_key, label, col in series:
        o = ols_ops30[ols_key]
        poly_path(
            [map_d(8.2, o["intercept"] + o["slope"] * 8.2),
             map_d(14.7, o["intercept"] + o["slope"] * 14.7)],
            col, "1.8"
        )
        for r in p3c_rows:
            lx = math.log2(r["r"])
            ly = math.log2(r[row_key])
            xx, yy = map_d(lx, ly)
            svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="3.0" fill="{col}" fill-opacity="0.84"/>')

    svg.append(f'<rect x="{gx0+6}" y="{gy0+4}" width="248" height="68" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    for idx, (_, ols_key, label, col) in enumerate(series):
        ly = gy0 + 17 + idx * 15
        o = ols_ops30[ols_key]
        svg.append(f'<line x1="{gx0+12}" y1="{ly-3}" x2="{gx0+26}" y2="{ly-3}" stroke="{col}" stroke-width="2.2"/>')
        svg.append(f'<text x="{gx0+31}" y="{ly}" class="note">{esc(label)}: α={o["slope"]:.3f}</text>')

    svg.append(
        f'<text x="{gx0+gw-6:.1f}" y="{gy0+gh-8:.1f}" text-anchor="end" class="note" style="fill:#991b1b;font-weight:700">'
        f'18b: IC {p3c_sum["b18_ic_weier_over_rho_ops30"]:.0f}x..{p3c_sum["b18_ic_theta_over_rho_ops30"]:.0f}x slower than rho</text>'
    )
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime subgroup order log2(r)</text>')
    svg.append(f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Counted ops30 = fmul + 30*finv (log2)</text>')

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
