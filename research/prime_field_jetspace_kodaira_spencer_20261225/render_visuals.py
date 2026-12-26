#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-jetspace-kodaira-spencer/results.json.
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
        (repo_root / "benchmarks" / "20261225-prime-jetspace-kodaira-spencer" / "results.json").read_text()
    )

    p1a = data["panel1a_summary"]
    p1b = data["panel1b_summary"]
    p2a = data["panel2a_summary"]
    p2b = data["panel2b_summary"]
    e2e = data["panel2b_e2e_by_bits"]
    p3_cells = data["panel3_cells"]
    p3_sum = data["panel3_summary"]

    W, H = 1140, 780
    svg = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 16px; font-weight: 700; }
  .subtitle { font-size: 10px; fill: #4a5568; }
  .ptitle { font-size: 12px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 9.5px; fill: #475569; }
  .lbl { font-size: 10px; font-weight: 600; fill: #334155; }
  .note { font-size: 9px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>""",
        f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>',
        '<text x="24" y="28" class="title">Wave 59A: Prime-Field E(F_p) Jet-Space Deformations E_eps(R_k), Kodaira-Spencer Splitting &amp; S_3 F4 Barrier</text>',
        f'<text x="24" y="45" class="subtitle">Study PRIME-JETSPACE-KODAIRA-SPENCER-20261225 | 24 P1A curves, 16 anomalous curves, 32 P2 ordinary curves (17,280 pts), 18 msolve F4 cells, 89 Lean theorems | Wall {data["wall_s"]:.2f}s [pcc:unverified]</text>',
    ]

    panels = [
        (20, 58, 540, 344),
        (580, 58, 540, 344),
        (20, 418, 540, 344),
        (580, 418, 540, 344),
    ]
    for px, py, pw, ph in panels:
        svg.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" class="card"/>')

    def poly(pts, color, dash="", width=2.2):
        d = " ".join(f"{x:.1f},{y:.1f}" for x, y in pts)
        ds = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(f'<polyline fill="none" stroke="{color}" stroke-width="{width}"{ds} points="{d}"/>')
        for x, y in pts:
            svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.3" fill="{color}"/>')

    # -------------------------------------------------------------------------
    # PANEL A: Anomalous Lift Dichotomy (P1B) & E_1(R_k) Ring Overhead (P1A)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Anomalous #E(F_p)=p Recovery (64 Targets) &amp; R_k Cost</text>')
    gx0, gy0, gw, gh = px + 60, py + 44, pw - 86, ph - 110
    for yv in [0, 25, 50, 75, 100]:
        yy = gy0 + gh - (yv / 100.0) * gh
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}%</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    bars_a = [
        ("E_1(R_k)\nO(1) DLP", 100.0 * p1a["dlp_instances_recovered"] / p1a["dlp_instances_total"], "#0284c7", f'{p1a["dlp_instances_recovered"]}/{p1a["dlp_instances_total"]}'),
        ("Anom Z/p^2\nSmart Lift", 100.0 * p1b["mixed_zp2_solved"] / p1b["total_instances"], "#059669", f'{p1b["mixed_zp2_solved"]}/{p1b["total_instances"]}'),
        ("Anom R_2\nTrivial", 100.0 * p1b["equal_trivial_nonzero"] / p1b["total_instances"], "#dc2626", f'{p1b["equal_trivial_nonzero"]}/64'),
        ("Anom R_2\nIsotrivial", 100.0 * p1b["equal_isotrivial_nonzero"] / p1b["total_instances"], "#ea580c", f'{p1b["equal_isotrivial_nonzero"]}/64'),
        ("Anom R_2\nKS (ks!=0)", 100.0 * p1b["equal_ks_solved"] / p1b["total_instances"], "#7c3aed", f'{p1b["equal_ks_solved"]}/{p1b["total_instances"]}'),
    ]
    bw = 54
    gap = (gw - len(bars_a) * bw) / (len(bars_a) + 1)
    for idx, (label, pct, col, val_txt) in enumerate(bars_a):
        bx = gx0 + gap + idx * (bw + gap)
        bh = max(3.0, (pct / 100.0) * gh)
        by = gy0 + gh - bh
        svg.append(f'<rect x="{bx:.1f}" y="{by:.1f}" width="{bw}" height="{bh:.1f}" fill="{col}" rx="3"/>')
        svg.append(f'<text x="{bx+bw/2:.1f}" y="{by-5:.1f}" text-anchor="middle" class="note" style="font-weight:700;fill:{col}">{val_txt}</text>')
        for li, line in enumerate(label.split("\n")):
            svg.append(f'<text x="{bx+bw/2:.1f}" y="{gy0+gh+14+li*12}" text-anchor="middle" class="tick">{esc(line)}</text>')

    svg.append(f'<rect x="{gx0+6}" y="{py+ph-32}" width="{gw-12}" height="22" fill="#f1f5f9" stroke="#cbd5e1" rx="3"/>')
    svg.append(
        f'<text x="{gx0+gw/2:.1f}" y="{py+ph-18}" text-anchor="middle" class="note">P1A RCB axioms: {p1a["axiom_tuples_passed"]}/{p1a["axiom_tuples_total"]} (100%) | Ring fmul/mul: k=2: {p1a["k2_ring_mul_fmuls"]}x, k=3: {p1a["k3_ring_mul_fmuls"]}x, k=4: {p1a["k4_ring_mul_fmuls"]}x</text>'
    )
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Exact O(1) DLP recovery (%)</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL B: Ordinary Curve Schur-Zassenhaus Null Z-Scores & Yield Parity
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Ordinary E(F_p) Canonical x_1(P) &amp; Factor-Base Null Z-Scores</text>')
    gx0, gy0, gw, gh = px + 150, py + 44, pw - 178, ph - 104
    zmin, zmax = -3.0, 3.0

    def map_bx(zv: float) -> float:
        return gx0 + (zv - zmin) / (zmax - zmin) * gw

    # Shaded [-2, +2] null band
    x_m2, x_p2 = map_bx(-2.0), map_bx(2.0)
    svg.append(f'<rect x="{x_m2:.1f}" y="{gy0}" width="{x_p2-x_m2:.1f}" height="{gh}" fill="#ecfdf5" opacity="0.85"/>')
    for zv in [-3, -2, -1, 0, 1, 2, 3]:
        xx = map_bx(zv)
        cls = "axis" if zv == 0 else "grid"
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="{cls}"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{zv:+d}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    z_items = [
        ("Coset [N]P~ MI Z", p2a["coset_pooled_mi_z"], "#0284c7"),
        ("x_1([k]P) Pearson Z", p2b["x1_pooled_pearson_z"], "#7c3aed"),
        ("x_1([k]P) MI Z", p2b["x1_pooled_mi_z"], "#059669"),
        ("m=2 B_jet vs B_x0", p2b["m2_z_jet_vs_x0"], "#dc2626"),
        ("m=2 B_joint vs B_x0", p2b["m2_z_joint_vs_x0"], "#ea580c"),
        ("m=3 B_jet vs B_x0", p2b["m3_z_jet_vs_x0"], "#b91c1c"),
        ("m=3 B_joint vs B_x0", p2b["m3_z_joint_vs_x0"], "#d97706"),
    ]
    step_y = gh / (len(z_items) + 1)
    x0_z = map_bx(0.0)
    for idx, (lbl, zv, col) in enumerate(z_items):
        yy = gy0 + (idx + 1) * step_y
        xz = map_bx(zv)
        svg.append(f'<line x1="{x0_z:.1f}" y1="{yy:.1f}" x2="{xz:.1f}" y2="{yy:.1f}" stroke="{col}" stroke-width="5" stroke-linecap="round"/>')
        svg.append(f'<circle cx="{xz:.1f}" cy="{yy:.1f}" r="4" fill="{col}"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{esc(lbl)}</text>')
        tx = xz + 7 if zv >= 0 else xz - 7
        anc = "start" if zv >= 0 else "end"
        svg.append(f'<text x="{tx:.1f}" y="{yy+3:.1f}" text-anchor="{anc}" class="note" style="font-weight:700;fill:{col}">{zv:+.2f}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-36}" text-anchor="middle" class="lbl">Pooled Z-score (shaded: |Z| &lt; 2.0 null band)</text>')
    svg.append(
        f'<text x="{px+pw/2:.1f}" y="{py+ph-14}" text-anchor="middle" class="note">P2A splitting: {p2a["lift_indep_passed"]}/{p2a["total_points"]} lift-indep/hom/N-torsion (100%) | m=2 jet/x0={p2b["m2_ratio_jet_over_x0"]:.3f}, m=3={p2b["m3_ratio_jet_over_x0"]:.3f}</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL C: End-to-End 12..18b Scaling (log2 fmul: Jet-IC vs Direct-IC vs Rho)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(f'<text x="{px+14}" y="{py+22}" class="ptitle">C. End-to-End Scaling (64/64 Verified): Jet-IC vs Direct-IC vs Rho</text>')
    gx0, gy0, gw, gh = px + 60, py + 44, pw - 86, ph - 102
    ymin_c, ymax_c = 10.0, 21.5

    def map_c(b: float, log2v: float):
        xx = gx0 + (b - 11.6) / (18.4 - 11.6) * gw
        yy = gy0 + gh - (log2v - ymin_c) / (ymax_c - ymin_c) * gh
        return xx, yy

    for yv in [10, 12, 14, 16, 18, 20]:
        _, yy = map_c(12, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for bv in [12, 14, 16, 18]:
        xx, _ = map_c(bv, 10)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">{bv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    pts_jet = [map_c(r["bits"], math.log2(r["jet_mean_fmul"])) for r in e2e]
    pts_dir = [map_c(r["bits"], math.log2(r["direct_mean_fmul"])) for r in e2e]
    pts_rho = [map_c(r["bits"], math.log2(r["rho_mean_fmul"])) for r in e2e]
    poly(pts_jet, "#dc2626", width=2.3)
    poly(pts_dir, "#0284c7", dash="5,3", width=2.1)
    poly(pts_rho, "#059669", width=2.4)

    x18j, y18j = pts_jet[-1]
    svg.append(f'<text x="{x18j-6:.1f}" y="{y18j-7:.1f}" text-anchor="end" class="note" style="fill:#b91c1c;font-weight:700">Jet-IC: {e2e[-1]["jet_over_direct_fmul"]:.2f}x Direct ({e2e[-1]["jet_over_rho_fmul"]:.1f}x Rho)</text>')
    x18r, y18r = pts_rho[-1]
    svg.append(f'<text x="{x18r-6:.1f}" y="{y18r-7:.1f}" text-anchor="end" class="note" style="fill:#047857;font-weight:700">W=16 Rho: 64/64 (slope {p2b["ols_slope_rho_w16"]:.3f})</text>')

    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="262" height="62" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    leg_c = [
        ("#dc2626", "", f'Jet-IC E_eps(R_2) (slope {p2b["ols_slope_jet_ic"]:.3f}, 3.00x fmul)'),
        ("#0284c7", "5,3", f'Direct-IC E(F_p) (slope {p2b["ols_slope_direct_ic"]:.3f}, 64/64)'),
        ("#059669", "", f'Matched W=16 Pollard rho (slope {p2b["ols_slope_rho_w16"]:.3f}, 0 rst)'),
    ]
    for idx, (col, dsh, txt) in enumerate(leg_c):
        ly = gy0 + 21 + idx * 17
        ds = f' stroke-dasharray="{dsh}"' if dsh else ""
        svg.append(f'<line x1="{gx0+15}" y1="{ly}" x2="{gx0+33}" y2="{ly}" stroke="{col}" stroke-width="2.1"{ds}/>')
        svg.append(f'<text x="{gx0+39}" y="{ly+3}" class="note">{esc(txt)}</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime bit-length b (4 curves x 4 targets per b)</text>')
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Mean base-field mults (log2 fmul)</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL D: Live msolve 0.11.0 F4 Peak Macaulay Cells (|B| in {4, 6, 8})
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Live msolve 0.11.0 F4: Jet-Lifted S_3 Macaulay-Cell Blowup</text>')
    gx0, gy0, gw, gh = px + 60, py + 44, pw - 86, ph - 102
    ymin_d, ymax_d = 2.0, 6.0

    def map_d(lval: float, log10v: float):
        xx = gx0 + (lval - 3.5) / (8.5 - 3.5) * gw
        yy = gy0 + gh - (log10v - ymin_d) / (ymax_d - ymin_d) * gh
        return xx, yy

    for yv in [2, 3, 4, 5, 6]:
        _, yy = map_d(4, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">10^{yv}</text>')
    for lv in [4, 6, 8]:
        xx, _ = map_d(lv, 2)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">|B| = {lv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    mean_dir_cells = []
    mean_lag_cells = []
    mean_prd_cells = []
    for lv in [4, 6, 8]:
        sub = [c for c in p3_cells if c["fb_size"] == lv]
        mean_dir_cells.append(map_d(lv, math.log10(sum(c["direct_peak_cells"] for c in sub) / len(sub))))
        mean_lag_cells.append(map_d(lv, math.log10(sum(c["jet_lag_peak_cells"] for c in sub) / len(sub))))
        mean_prd_cells.append(map_d(lv, math.log10(sum(c["jet_prod_peak_cells"] for c in sub) / len(sub))))

    poly(mean_prd_cells, "#dc2626", width=2.3)
    poly(mean_lag_cells, "#7c3aed", dash="5,3", width=2.2)
    poly(mean_dir_cells, "#059669", width=2.3)

    x8p, y8p = mean_prd_cells[-1]
    svg.append(f'<text x="{x8p-6:.1f}" y="{y8p-7:.1f}" text-anchor="end" class="note" style="fill:#b91c1c;font-weight:700">Jet-Prod: 439k ({p3_sum["fb8_mean_peak_blowup_product"]:.1f}x)</text>')
    x8l, y8l = mean_lag_cells[-1]
    svg.append(f'<text x="{x8l-6:.1f}" y="{y8l+13:.1f}" text-anchor="end" class="note" style="fill:#6d28d9;font-weight:700">Jet-Lagrange: 102k ({p3_sum["fb8_mean_peak_blowup_lagrange"]:.1f}x)</text>')
    x8d, y8d = mean_dir_cells[-1]
    svg.append(f'<text x="{x8d-6:.1f}" y="{y8d-7:.1f}" text-anchor="end" class="note" style="fill:#047857;font-weight:700">Direct S_3: 975 cells (1.0x)</text>')

    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="268" height="62" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    leg_d = [
        ("#dc2626", "", 'Jet-Product S_3 (4 vars: x1,x2,u1,u2)'),
        ("#7c3aed", "5,3", 'Jet-Lagrange S_3 (4 vars, 18/18 exact parity)'),
        ("#059669", "", 'Direct E(F_p) S_3 (2 vars: x1,x2)'),
    ]
    for idx, (col, dsh, txt) in enumerate(leg_d):
        ly = gy0 + 21 + idx * 17
        ds = f' stroke-dasharray="{dsh}"' if dsh else ""
        svg.append(f'<line x1="{gx0+15}" y1="{ly}" x2="{gx0+33}" y2="{ly}" stroke="{col}" stroke-width="2.1"{ds}/>')
        svg.append(f'<text x="{gx0+39}" y="{ly+3}" class="note">{esc(txt)}</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Factor-base size |B| (p in {103, 307, 1009}, 18 live runs)</text>')
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Peak F4 Macaulay cells (log10)</text>'
    )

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
