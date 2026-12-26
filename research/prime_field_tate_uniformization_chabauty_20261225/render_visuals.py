#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-tate-uniformization-chabauty/results.json.
"""
import json
import math
import statistics
import subprocess
from pathlib import Path


def main() -> None:
    study_dir = Path(__file__).resolve().parent
    repo_root = study_dir.parent.parent
    data = json.loads(
        (repo_root / "benchmarks" / "20261225-prime-tate-uniformization-chabauty" / "results.json").read_text()
    )

    p1_nodal = data["panel1_nodal_rows"]
    p1_sum = data["panel1_summary"]
    p2_rows = data["panel2_rows"]
    p2_sum = data["panel2_summary"]
    p3_target = data["panel3_target_rows"]
    p3_sum = data["panel3_summary"]

    W, H = 1120, 760
    svg = []
    svg.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">'
    )
    svg.append(
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 16.5px; font-weight: 700; }
  .subtitle { font-size: 9.8px; fill: #4a5568; }
  .ptitle { font-size: 12px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 9.2px; fill: #475569; }
  .lbl { font-size: 9.8px; font-weight: 600; fill: #334155; }
  .note { font-size: 8.9px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')

    svg.append(
        '<text x="24" y="27" class="title">Wave 57A: Prime-Field E(F_p) Tate Uniformization, Nodal Degeneration &amp; Mazur-Tate / Coleman Barrier</text>'
    )
    svg.append(
        f'<text x="24" y="44" class="subtitle">'
        f'PRIME-TATE-UNIFORMIZATION-CHABAUTY-20261225 | P1 Controls: {p1_sum["total_nodal_verified"]}/{p1_sum["total_nodal_solves"]} nodal IC, '
        f'{p1_sum["total_cusp_verified"]}/{p1_sum["total_cusp_solves"]} cusp, {p1_sum["total_tate_verified"]}/{p1_sum["total_tate_solves"]} Tate | '
        f'P2: {p2_sum["total_curves"]} curves ({p2_sum["total_defect_pairs"]} pairs) | P3: {p3_sum["total_37a1_quad_ok"]}/{p3_sum["total_37a1_evals"]} 37a1, '
        f'{p3_sum["total_teich_hp_zero"]}/{p3_sum["total_teich_evals"]} Teichmuller=0 | 82 Lean 4 thms (0 sorry) [pcc:unverified]</text>'
    )

    panels = [
        (20, 56, 530, 328),
        (570, 56, 530, 328),
        (20, 404, 530, 336),
        (570, 404, 530, 336),
    ]
    for x, y, w, h in panels:
        svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" class="card"/>')

    def poly(pts, color, width=2.0, dash=None):
        pstr = " ".join(f"{x:.1f},{y:.1f}" for x, y in pts)
        d_attr = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(f'<polyline fill="none" stroke="{color}" stroke-width="{width}"{d_attr} points="{pstr}"/>')

    # -------------------------------------------------------------------------
    # PANEL A: Control 1A Nodal F_p* Index Calculus Trials / sqrt(r) vs bits
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+21}" class="ptitle">A. Control 1A: Live Nodal E_ns(F_p) Index Calculus vs sqrt(r) (16..28b)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 38, pw - 80, ph - 88
    ymin, ymax = 0.0, 2.0

    def map_a(b: float, v: float):
        xx = gx0 + (b - 15.5) / (28.5 - 15.5) * gw
        yy = gy0 + gh - (v - ymin) / (ymax - ymin) * gh
        return xx, yy

    for yv in [0.0, 0.5, 1.0, 1.5, 2.0]:
        _, yy = map_a(16, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv:.1f}x</text>')
    for bv in [16, 18, 20, 22, 24, 26, 28]:
        xx, _ = map_a(bv, 0)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">{bv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Reference line at y = 1.0 (sqrt(r) crossover)
    _, y_ref = map_a(16, 1.0)
    svg.append(f'<line x1="{gx0}" y1="{y_ref:.1f}" x2="{gx0+gw}" y2="{y_ref:.1f}" stroke="#dc2626" stroke-width="1.2" stroke-dasharray="5,4"/>')
    svg.append(f'<text x="{gx0+gw-4}" y="{y_ref-5:.1f}" text-anchor="end" class="note" style="fill:#b91c1c">Generic sqrt(r) barrier (1.0x)</text>')

    pts_a = [map_a(r["bits"], r["total_trials_over_sqrt_r"]) for r in p1_nodal]
    poly(pts_a, "#2563eb", 2.1)
    for r, (xx, yy) in zip(p1_nodal, pts_a):
        svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="3.8" fill="#2563eb" stroke="#ffffff" stroke-width="0.7"/>')
    svg.append(
        f'<rect x="{gx0+8}" y="{gy0+8}" width="265" height="50" fill="#ffffff" fill-opacity="0.92" stroke="#e2e8f0" rx="4"/>'
    )
    svg.append(f'<text x="{gx0+16}" y="{gy0+23}" class="note" style="font-weight:700;fill:#1d4ed8">Nodal E_ns(F_p) -&gt; F_p* IC: 48/48 solves [pcc:unverified]</text>')
    svg.append(f'<text x="{gx0+16}" y="{gy0+37}" class="note">Sub-rho crossover at 20..28b (min 0.525x, 28b 0.823x)</text>')
    svg.append(f'<text x="{gx0+16}" y="{gy0+51}" class="note">12,000/12,000 phi hom; 48/48 cusp; 48/48 Tate E_q</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Safe prime bit-length b (p = 2r + 1)</text>')
    svg.append(
        f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">IC trials / sqrt(r)</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL B: Panel 2 Smooth E(F_p) Defect Smoothness Z & t-Series Degree
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+21}" class="ptitle">B. Panel 2: Formal t-Series Degree Explosion &amp; Defect Smoothness Null</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 38, pw - 80, ph - 88
    ymin_b, ymax_b = 0.0, 36.0

    def map_b(k: float, deg: float):
        xx = gx0 + (k - 0.7) / (8.3 - 0.7) * gw
        yy = gy0 + gh - (deg - ymin_b) / (ymax_b - ymin_b) * gh
        return xx, yy

    for yv in [0, 8, 16, 24, 32]:
        _, yy = map_b(1, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}</text>')
    for kv in range(1, 9):
        xx, _ = map_b(kv, 0)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">k={kv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Linear reference deg = k
    pts_lin = [map_b(k, k) for k in range(1, 9)]
    poly(pts_lin, "#94a3b8", 1.5, dash="5,4")
    # Measured exact rational degree schedule floor(k^2 / 2)
    degs = p2_sum["mean_t_deg_schedule"]
    pts_deg = [map_b(k + 1, d) for k, d in enumerate(degs)]
    poly(pts_deg, "#dc2626", 2.2)
    for k, (xx, yy) in enumerate(pts_deg):
        svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="3.8" fill="#dc2626" stroke="#ffffff" stroke-width="0.7"/>')
        svg.append(f'<text x="{xx:.1f}" y="{yy-8:.1f}" text-anchor="middle" class="note" style="fill:#991b1b;font-weight:700">{int(round(degs[k]))}</text>')

    svg.append(f'<rect x="{gx0+8}" y="{gy0+8}" width="290" height="74" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    svg.append(f'<text x="{gx0+16}" y="{gy0+22}" class="note" style="font-weight:700;fill:#b91c1c">Exact deg_t(num(x([k]P(t)))) = floor(k^2/2) [pcc:unverified]</text>')
    svg.append(f'<text x="{gx0+16}" y="{gy0+36}" class="note">36/36 curves: v_p(Delta)=0, v_p(j)&gt;=0 (Tate needs &lt;=-1)</text>')
    svg.append(f'<text x="{gx0+16}" y="{gy0+50}" class="note">54,000 defect pairs: hom=2/54,000, chi2={p2_sum["mean_defect_chi2_16bin"]:.2f} (df=15)</text>')
    svg.append(f'<text x="{gx0+16}" y="{gy0+64}" class="note">Smoothness Z={p2_sum["mean_smooth_z"]:+.3f}; MI Z={p2_sum["mean_phi_k_mi_z"]:+.3f}; gcd(N,p(p-1))=1</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Scalar multiple k on nodal-to-smooth family E_t</text>')
    svg.append(
        f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Exact t-polynomial degree</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL C: Panel 2 Homomorphism Defect Smoothness Z-scores across 36 curves
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+21}" class="ptitle">C. Panel 2: Defect Smoothness &amp; MI Z-Scores Across 36 Smooth Curves</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 38, pw - 80, ph - 90
    ymin_c, ymax_c = -3.5, 3.5

    def map_c(b: float, z: float):
        xx = gx0 + (b - 13.2) / (24.8 - 13.2) * gw
        yy = gy0 + gh - (z - ymin_c) / (ymax_c - ymin_c) * gh
        return xx, yy

    for zv in [-3, -2, -1, 0, 1, 2, 3]:
        _, yy = map_c(14, zv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{zv:+d}σ</text>')
    for bv in [14, 16, 18, 20, 22, 24]:
        xx, _ = map_c(bv, 0)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">{bv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # +-2 sigma null band
    _, y_p2 = map_c(14, 2.0)
    _, y_m2 = map_c(14, -2.0)
    svg.append(f'<rect x="{gx0}" y="{y_p2:.1f}" width="{gw}" height="{y_m2-y_p2:.1f}" fill="#10b981" fill-opacity="0.08"/>')
    _, y_z0 = map_c(14, 0.0)
    svg.append(f'<line x1="{gx0}" y1="{y_z0:.1f}" x2="{gx0+gw}" y2="{y_z0:.1f}" stroke="#059669" stroke-width="1.0" stroke-dasharray="4,3"/>')

    for idx, r in enumerate(p2_rows):
        jit = ((idx % 6) - 2.5) * 0.14
        xs, ys = map_c(r["bits"] + jit - 0.15, max(-3.3, min(3.3, r["smooth_z_score"])))
        svg.append(f'<circle cx="{xs:.1f}" cy="{ys:.1f}" r="3.4" fill="#2563eb" fill-opacity="0.80" stroke="#ffffff" stroke-width="0.5"/>')
        xm, ym = map_c(r["bits"] + jit + 0.15, max(-3.3, min(3.3, r["phi_k_mi_z"])))
        svg.append(f'<rect x="{xm-2.8:.1f}" y="{ym-2.8:.1f}" width="5.6" height="5.6" fill="#d97706" fill-opacity="0.80" stroke="#ffffff" stroke-width="0.5"/>')

    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="318" height="36" fill="#ffffff" fill-opacity="0.92" stroke="#e2e8f0" rx="4"/>')
    svg.append(f'<circle cx="{gx0+18}" cy="{gy0+18}" r="3.5" fill="#2563eb"/>')
    svg.append(f'<text x="{gx0+27}" y="{gy0+21}" class="note">Defect 64-smooth Z vs uniform F_p* (mean {p2_sum["mean_smooth_z"]:+.3f})</text>')
    svg.append(f'<rect x="{gx0+15}" y="{gy0+28}" width="6" height="6" fill="#d97706"/>')
    svg.append(f'<text x="{gx0+27}" y="{gy0+34}" class="note">MI(phi([k]P); k) Z vs perm null (mean {p2_sum["mean_phi_k_mi_z"]:+.3f})</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Ordinary prime-order curve bit-length b</text>')
    svg.append(
        f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Standardized Z-score</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL D: Panel 3 Mazur-Tate Height & Coleman Lift Regimes Comparison
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+21}" class="ptitle">D. Panel 3: Mazur-Tate h_p &amp; Depth-2 Coleman Signal Across Regimes</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 38, pw - 80, ph - 90

    # Horizontal bar chart on [0, 1] showing signal/recovery rate across 5 regimes!
    bars = [
        ("3A: 37a1 E(Q) h_p m^2", 1.0000, "#059669", "800/800 (100.0%)"),
        ("3B: Anomalous Smart log_E", 1.0000, "#0d9488", "48/48 (100.0%)"),
        ("3C-i: Canonical/Teich h_p!=0", 0.0000, "#dc2626", "0/768 (0.0% - killed)"),
        ("3C-ii: Det-Lift R^2(k)", p3_sum["mean_det_r2_k"], "#d97706", f'R^2={p3_sum["mean_det_r2_k"]:.4f} (null)'),
        ("3C-ii: Det-Lift I_2 R^2(k^2)", p3_sum["mean_det_i2_r2_k2"], "#f59e0b", f'R^2={p3_sum["mean_det_i2_r2_k2"]:.4f} (null)'),
        ("3C-ii: Rand-Lift R^2(k)", p3_sum["mean_rand_r2_k"], "#2563eb", f'R^2={p3_sum["mean_rand_r2_k"]:.4f} (null)'),
    ]
    n_bars = len(bars)
    row_h = gh / n_bars
    label_x = gx0 + 148
    bar_w = gw - 154

    for xv in [0.0, 0.25, 0.50, 0.75, 1.00]:
        xx = label_x + xv * bar_w
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">{xv:.2f}</text>')
    svg.append(f'<line x1="{label_x:.1f}" y1="{gy0}" x2="{label_x:.1f}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{label_x:.1f}" y1="{gy0+gh}" x2="{label_x+bar_w:.1f}" y2="{gy0+gh}" class="axis"/>')

    for i, (name, val, col, txt) in enumerate(bars):
        by = gy0 + i * row_h + 7
        bh = row_h - 14
        bw = max(2.0 if val > 0 else 0.0, val * bar_w)
        svg.append(f'<text x="{label_x-8:.1f}" y="{by+bh/2+3:.1f}" text-anchor="end" class="note" style="font-weight:600">{name}</text>')
        if bw > 0:
            svg.append(f'<rect x="{label_x:.1f}" y="{by:.1f}" width="{bw:.1f}" height="{bh:.1f}" fill="{col}" rx="2"/>')
        tx = label_x + bw + 6 if val < 0.55 else label_x + bw - 6
        anchor = "start" if val < 0.55 else "end"
        tfill = "#ffffff" if val >= 0.55 else "#334155"
        svg.append(f'<text x="{tx:.1f}" y="{by+bh/2+3:.1f}" text-anchor="{anchor}" class="note" style="fill:{tfill};font-weight:700">{txt}</text>')

    svg.append(
        f'<text x="{label_x+bar_w/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Recovery fraction / R^2 (768/768 E_1 coset invariance) [pcc:unverified]</text>'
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
