#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-ritt-lattes-chebyshev-dickson-wall/results.json.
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
        (
            repo_root
            / "benchmarks"
            / "20261225-prime-ritt-lattes-chebyshev-dickson-wall"
            / "results.json"
        ).read_text()
    )

    p1_rows = data["panel1_by_bits"]
    p1_sum = data["panel1_summary"]
    p2_rows = data["panel2_by_bits"]
    p2_sum = data["panel2_summary"]
    p3_sum = data["panel3_summary"]
    p3b = data["panel3b_lift_metrics"]
    p4_rows = data["panel4_by_bits"]
    p4_sum = data["panel4_summary"]

    W, H = 1140, 780
    svg = []
    svg.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">'
    )
    svg.append(
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 15.2px; font-weight: 700; }
  .subtitle { font-size: 9.6px; fill: #4a5568; }
  .ptitle { font-size: 11.4px; font-weight: 700; fill: #0f172a; }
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
        '<text x="24" y="27" class="title">Wave 94D: Ritt Theorem Trichotomy — Chebyshev/Dickson &amp; Power Sub-Rho Breaks vs E(F_p) Lattes Wall</text>'
    )
    svg.append(
        f'<text x="24" y="44" class="subtitle">Study PRIME-RITT-LATTES-CHEBYSHEV-DICKSON-COMMUTING-EC-WALL-20261225 | 20 T_2 + 20 F_p^* breaks, 28 cold EC (28k lifts, 112 rho), 153 Lean 4 thms | Wall {data["wall_s"]:.3f}s [pcc:unverified]</text>'
    )

    panels = [
        (20, 56, 540, 346),
        (580, 56, 540, 346),
        (20, 416, 540, 346),
        (580, 416, 540, 346),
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
    # PANEL A: Chebyshev/Dickson T_2(F_p) Z[i] IC vs T_2 Pollard Rho (12..22b)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Chebyshev/Dickson D_k(x,1): Z[i] T_2 IC vs T_2 Rho (20 Primes, 12..22b)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 40, pw - 80, ph - 96
    ymin_a, ymax_a = 4.5, 11.5

    def map_a(b: float, v_log2: float):
        xx = gx0 + (b - 11.4) / (22.6 - 11.4) * gw
        yy = gy0 + gh - (v_log2 - ymin_a) / (ymax_a - ymin_a) * gh
        return xx, yy

    for yv in [5, 6, 7, 8, 9, 10, 11]:
        _, yy = map_a(12, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for bv in [12, 14, 16, 18, 20, 22]:
        xx, _ = map_a(bv, 5)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">{bv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    pts_t2_rho = [map_a(r["bits"], math.log2(r["mean_rho_ops"])) for r in p1_rows]
    pts_t2_tot = [map_a(r["bits"], math.log2(r["mean_ic_total_ops"])) for r in p1_rows]
    pts_t2_tr = [map_a(r["bits"], math.log2(r["mean_ic_trials"])) for r in p1_rows]
    poly(pts_t2_rho, "#dc2626", width=2.3)
    poly(pts_t2_tot, "#0284c7", dash="5,3", width=2.1)
    poly(pts_t2_tr, "#059669", width=2.3)

    svg.append(
        f'<rect x="{gx0+8}" y="{gy0+6}" width="310" height="58" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>'
    )
    leg_a = [
        ("#dc2626", "", f'T_2(F_p) W=16 rho (20/20, OLS {p1_sum["ols_slope_t2_rho_ops"]:.3f})'),
        ("#0284c7", "5,3", f'Z[i] IC total ops (20/20, OLS {p1_sum["ols_slope_ic_total_ops"]:.3f} << 0.50)'),
        ("#059669", "", f'Z[i] IC trials (OLS {p1_sum["ols_slope_ic_trials"]:.3f}, {p1_sum["speedup_22b_trials"]:.2f}x at 22b)'),
    ]
    for idx, (col, dsh, txt) in enumerate(leg_a):
        ly = gy0 + 20 + idx * 17
        ds = f' stroke-dasharray="{dsh}"' if dsh else ""
        svg.append(f'<line x1="{gx0+14}" y1="{ly}" x2="{gx0+32}" y2="{ly}" stroke="{col}" stroke-width="2.1"{ds}/>')
        svg.append(f'<text x="{gx0+38}" y="{ly+3}" class="note">{esc(txt)}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime bit-length b (2,000/2,000 commutation &amp; covering exact)</text>')
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Work (log2 scale)</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL B: Power x^k F_p^* IC vs F_p^* Rho & Cold EC W=16 <-1>-Rho
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Power x^k F_p^* IC (OLS {p2_sum["ols_slope_ic_trials"]:.3f}) vs F_p^* Rho &amp; Cold E(F_p) Rho</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 40, pw - 80, ph - 96
    ymin_b, ymax_b = 4.5, 11.2

    def map_b(b: float, v_log2: float):
        xx = gx0 + (b - 11.5) / (20.5 - 11.5) * gw
        yy = gy0 + gh - (v_log2 - ymin_b) / (ymax_b - ymin_b) * gh
        return xx, yy

    for yv in [5, 6, 7, 8, 9, 10, 11]:
        _, yy = map_b(12, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for bv in [12, 14, 16, 18, 20]:
        xx, _ = map_b(bv, 5)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">{bv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    pts_ec_rho = [map_b(r["bits"], math.log2(r["mean_rho_ops"])) for r in p4_rows]
    pts_fp_rho = [map_b(r["bits"], math.log2(r["mean_rho_ops"])) for r in p2_rows]
    pts_fp_tr = [map_b(r["bits"], math.log2(r["mean_ic_trials"])) for r in p2_rows]
    poly(pts_ec_rho, "#7c3aed", width=2.3)
    poly(pts_fp_rho, "#dc2626", dash="5,3", width=2.1)
    poly(pts_fp_tr, "#059669", width=2.3)

    svg.append(
        f'<rect x="{gx0+8}" y="{gy0+6}" width="322" height="58" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>'
    )
    leg_b = [
        ("#7c3aed", "", f'Cold E(F_p) W=16 rho (112/112, OLS {p4_sum["cold_rho_ols_slope"]:.3f}, S={p4_sum["cold_rho_mean_s"]:.2f})'),
        ("#dc2626", "5,3", f'F_p^* W=16 rho (20/20, OLS {p2_sum["ols_slope_fp_rho_ops"]:.3f})'),
        ("#059669", "", f'F_p^* rational IC trials (20/20, OLS {p2_sum["ols_slope_ic_trials"]:.3f}, {p2_sum["speedup_20b_trials"]:.2f}x)'),
    ]
    for idx, (col, dsh, txt) in enumerate(leg_b):
        ly = gy0 + 20 + idx * 17
        ds = f' stroke-dasharray="{dsh}"' if dsh else ""
        svg.append(f'<line x1="{gx0+14}" y1="{ly}" x2="{gx0+32}" y2="{ly}" stroke="{col}" stroke-width="2.1"{ds}/>')
        svg.append(f'<text x="{gx0+38}" y="{ly+3}" class="note">{esc(txt)}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime bit-length b (Kozen-Landau D_6 &amp; x^6: 20/20 in 10 ops)</text>')
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Mean operations (log2 scale)</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL C: Ritt Trichotomy Denominator Degree Explosion deg(psi_k^2) = k^2 - 1
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Ritt Non-Polynomiality: Lattes deg(psi_k^2)=k^2-1 vs Poly 0 (112/112 gcd=1)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 42, pw - 80, ph - 96

    ks = [2, 3, 4, 5]
    den_degs = [3, 8, 15, 24]
    num_degs = [4, 9, 16, 25]

    def map_c(k_idx: float, deg: float):
        xx = gx0 + (k_idx + 0.5) / 4.0 * gw
        yy = gy0 + gh - (deg / 28.0) * gh
        return xx, yy

    for yv in [0, 5, 10, 15, 20, 25]:
        _, yy = map_c(0, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    bw = 26.0
    y0 = gy0 + gh
    for idx, (k, dd, nd) in enumerate(zip(ks, den_degs, num_degs)):
        xc, _ = map_c(idx, 0)
        _, y_nd = map_c(idx, nd)
        _, y_dd = map_c(idx, dd)
        svg.append(f'<rect x="{xc-bw-2:.1f}" y="{y_nd:.1f}" width="{bw:.1f}" height="{y0-y_nd:.1f}" fill="#0284c7" fill-opacity="0.85" rx="2"/>')
        svg.append(f'<rect x="{xc+2:.1f}" y="{y_dd:.1f}" width="{bw:.1f}" height="{y0-y_dd:.1f}" fill="#dc2626" fill-opacity="0.85" rx="2"/>')
        svg.append(f'<text x="{xc-bw/2-2:.1f}" y="{y_nd-4:.1f}" text-anchor="middle" class="note">{nd}</text>')
        svg.append(f'<text x="{xc+bw/2+2:.1f}" y="{y_dd-4:.1f}" text-anchor="middle" class="note">{dd}</text>')
        svg.append(f'<text x="{xc:.1f}" y="{y0+15}" text-anchor="middle" class="tick">k={k}</text>')

    svg.append(
        f'<rect x="{gx0+8}" y="{gy0+6}" width="318" height="62" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>'
    )
    svg.append(f'<rect x="{gx0+14}" y="{gy0+14}" width="12" height="9" fill="#0284c7"/>')
    svg.append(f'<text x="{gx0+32}" y="{gy0+22}" class="note">Lattes deg(phi_k) = k^2 (280/280 commutation exact)</text>')
    svg.append(f'<rect x="{gx0+14}" y="{gy0+30}" width="12" height="9" fill="#dc2626"/>')
    svg.append(f'<text x="{gx0+32}" y="{gy0+38}" class="note">Lattes deg(psi_k^2) = k^2 - 1 (112/112 gcd(phi_k, psi_k^2)=1)</text>')
    svg.append(f'<text x="{gx0+14}" y="{gy0+55}" class="note">Power x^k &amp; Dickson D_k: deg(denom) = 0 (2 branch pts, g=0 vs 4, g=1)</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Multiplier k (28/28 Bezout L_2 &amp; squarefree cubic verified)</text>')
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Univariate polynomial degree</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL D: Cold Bergamo/Chebyshev Lift Zero-Leakage ROC-AUC (28,000 Targets)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Cold Bergamo Quadratic Lift Audit (28,000 E(F_p) Targets vs T_2 Control)</text>'
    )
    gx0, gy0, gw, gh = px + 150, py + 42, pw - 174, ph - 96

    bars = [
        ("T_2 Chebyshev Control", 1.0000, "#059669"),
        ("leg_disc_Q -> MSB(k)", p3b[0]["auc"], "#0284c7"),
        ("leg_disc_Q -> LSB(k)", p3b[1]["auc"], "#0284c7"),
        ("trace_v_Q -> MSB(k)", p3b[3]["auc"], "#7c3aed"),
        ("trace_v_Q -> k mod 3", p3b[5]["auc"], "#7c3aed"),
        ("sqrt_comp_Q -> MSB(k)", p3b[6]["auc"], "#0284c7"),
        ("sqrt_comp_Q -> k mod 3", p3b[8]["auc"], "#0284c7"),
        ("dickson_d2 -> MSB(k)", p3b[9]["auc"], "#ea580c"),
        ("lift_ratio -> MSB(k)", p3b[12]["auc"], "#ea580c"),
        ("lift_ratio -> k mod 3", p3b[14]["auc"], "#ea580c"),
    ]

    def map_dx(v: float):
        return gx0 + (v - 0.40) / (1.02 - 0.40) * gw

    for xv in [0.40, 0.50, 0.60, 0.70, 0.80, 0.90, 1.00]:
        xx = map_dx(xv)
        cls = "axis" if abs(xv - 0.50) < 1e-6 else "grid"
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="{cls}"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv:.2f}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    row_h = gh / len(bars)
    for i, (label, val, col) in enumerate(bars):
        yc = gy0 + i * row_h + row_h * 0.5
        bh = row_h * 0.62
        x_start = map_dx(0.40)
        x_end = map_dx(val)
        svg.append(
            f'<rect x="{x_start:.1f}" y="{yc-bh/2:.1f}" width="{max(2.0, x_end-x_start):.1f}" height="{bh:.1f}" fill="{col}" fill-opacity="0.82" rx="2"/>'
        )
        svg.append(f'<text x="{gx0-6}" y="{yc+3:.1f}" text-anchor="end" class="note">{esc(label)}</text>')
        svg.append(f'<text x="{x_end+4:.1f}" y="{yc+3:.1f}" class="note">{val:.4f}</text>')

    svg.append(
        f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">ROC-AUC (0/28 cold Chebyshev &amp; poly solves; max |Z|={p3_sum["lift_max_abs_auc_z"]:.2f}, MI={p3_sum["lift_max_mi_bc_bits"]:.6f}b)</text>'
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
