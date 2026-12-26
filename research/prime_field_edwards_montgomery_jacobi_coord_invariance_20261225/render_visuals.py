#!/usr/bin/env python3
"""Generate publication-grade 4-panel vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-edwards-montgomery-jacobi-coord-invariance/results.json.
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
            / "20261225-prime-edwards-montgomery-jacobi-coord-invariance"
            / "results.json"
        ).read_text()
    )

    p1 = data["panel1_positive_control_a"]
    p2 = data["panel2_positive_control_b"]
    p3 = data["panel3_cold_invariance"]
    p4 = data["panel4_e2e_ecdlp"]

    W, H = 1120, 760
    svg = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 15.2px; font-weight: 700; }
  .subtitle { font-size: 9.4px; fill: #475569; }
  .ptitle { font-size: 11.8px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 8.8px; fill: #475569; }
  .lbl { font-size: 9.4px; font-weight: 600; fill: #334155; }
  .note { font-size: 8.5px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>""",
        f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>',
        '<text x="24" y="28" class="title">Wave 75C: Birational Curve Models (Edwards, Montgomery, Hessian vs Weierstrass) on Prime-Field E(F_p) ECDLP</text>',
        f'<text x="24" y="45" class="subtitle">'
        f'PRIME-EDWARDS-MONTGOMERY-JACOBI-COORD-INVARIANCE-20261225 | P1: {p1["total_hom_passed"]}/{p1["total_hom_checks"]} iso, '
        f'{p1["fmul_speedup_swproj_over_mont"]:.2f}x Mont / {p1["wall_speedup_swproj_over_ed"]:.2f}x Ed | '
        f'P2: {p2["unclamped_exact"]}/{p2["unclamped_total"]} leak vs {p2["clamped_nontrivial_projections"]}/{p2["clamped_total"]} clamped | '
        f'P3: 64k pts max|Z|={p3["max_abs_z_smoothness"]:.2f} | P4: {p4["total_verified"]}/{p4["total_solves"]} E2E | Lean 4: 114 thms [pcc:unverified]</text>',
    ]

    panels = [
        (20, 58, 530, 326),
        (570, 58, 530, 326),
        (20, 404, 530, 336),
        (570, 404, 530, 336),
    ]
    for x, y, w, h in panels:
        svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" class="card"/>')

    # -------------------------------------------------------------------------
    # PANEL A: Positive Control A — Scalar Multiplication F_p-Muls (12b..20b)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Positive Control A: Scalar-Mul Cost &amp; Speedup (40 Curves, 12b..20b)</text>'
    )
    gx0, gy0, gw, gh = px + 148, py + 44, pw - 196, ph - 88
    bars_a = [
        ("SW Affine (inv)", p1["sw_affine_fmul_avg"], "#94a3b8", "1.00x aff"),
        ("SW Projective", p1["sw_proj_fmul_avg"], "#64748b", "1.00x proj"),
        ("SW Jacobian", p1["sw_jac_fmul_avg"], "#475569", f'{p1["sw_proj_fmul_avg"]/p1["sw_jac_fmul_avg"]:.2f}x proj'),
        ("Hessian Proj", p1["hess_proj_fmul_avg"], "#d97706", f'{p1["fmul_speedup_swproj_over_hess"]:.2f}x vs SWp'),
        ("Twisted Ed Ext", p1["ed_ext_fmul_avg"], "#2563eb", f'{p1["fmul_speedup_swproj_over_ed"]:.2f}x fmul / {p1["wall_speedup_swproj_over_ed"]:.2f}x ns'),
        ("Mont x-Ladder", p1["mont_xladder_fmul_avg"], "#059669", f'{p1["fmul_speedup_swproj_over_mont"]:.2f}x fmul / {p1["wall_speedup_swproj_over_mont"]:.2f}x ns'),
    ]
    max_v = 520.0
    for tick in [0, 100, 200, 300, 400, 500]:
        xx = gx0 + (tick / max_v) * gw
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{tick}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')
    row_h = gh / len(bars_a)
    for i, (lbl, val, col, tag) in enumerate(bars_a):
        yy = gy0 + i * row_h + 7
        bw = (val / max_v) * gw
        svg.append(f'<rect x="{gx0}" y="{yy:.1f}" width="{bw:.1f}" height="{row_h-14:.1f}" fill="{col}" rx="3"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+row_h/2-4:.1f}" text-anchor="end" class="note">{esc(lbl)}</text>')
        svg.append(f'<text x="{gx0+bw+6:.1f}" y="{yy+row_h/2-4:.1f}" class="note">{val:.1f} ({esc(tag)})</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Mean F_p multiplications per scalar_mul (20,000/20,000 iso &amp; parity)</text>')

    # -------------------------------------------------------------------------
    # PANEL B: Positive Control B — Small-Torsion Leakage vs Clamping
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Positive Control B: Small-Torsion Cofactor Leakage vs Clamping</text>'
    )
    gx0, gy0, gw, gh = px + 62, py + 48, pw - 96, ph - 96
    bars_b = [
        ("h=8 Unclamped", p2["mi_h8_bits"], "#dc2626", "160/160 exact"),
        ("h=4 Unclamped", p2["mi_h4_bits"], "#ea580c", "160/160 exact"),
        ("h=3 Unclamped", p2["mi_h3_bits"], "#d97706", "320/320 exact"),
        ("Clamped [h]E", p2["clamped_mi_bits"], "#059669", "0/640 leak"),
    ]
    max_b = 3.4
    for tick in [0.0, 1.0, 2.0, 3.0]:
        yy = gy0 + gh - (tick / max_b) * gh
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{tick:.1f}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')
    slot_w = gw / len(bars_b)
    for i, (lbl, val, col, tag) in enumerate(bars_b):
        cx = gx0 + (i + 0.5) * slot_w
        bw = slot_w * 0.54
        bh = max(3.0, (val / max_b) * gh)
        yy = gy0 + gh - bh
        svg.append(f'<rect x="{cx-bw/2:.1f}" y="{yy:.1f}" width="{bw:.1f}" height="{bh:.1f}" fill="{col}" rx="3"/>')
        svg.append(f'<text x="{cx:.1f}" y="{yy-15:.1f}" text-anchor="middle" class="note">{val:.3f} bits</text>')
        svg.append(f'<text x="{cx:.1f}" y="{yy-4:.1f}" text-anchor="middle" class="tick">{esc(tag)}</text>')
        svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="note">{esc(lbl)}</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Empirical MI I(k mod h; [r]Q) in bits (O(1) &lt;= 8 ops vs 0.000 bits clamped)</text>')

    # -------------------------------------------------------------------------
    # PANEL C: Cold Coordinate-Model Energy & S_3 2-Split Invariance (5 Models)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Cold Prime-Subgroup Invariance: Energy &amp; S_3 2-Split Yield (5 Projections)</text>'
    )
    gx0, gy0, gw, gh = px + 62, py + 48, pw - 90, ph - 98
    models_c = [
        ("SW x", p3["energy_ratio_w"], p3["split_ratio_w_over_rand"], p3["z_w_me"]),
        ("Mont u", p3["energy_ratio_m"], p3["split_ratio_m_over_rand"], p3["z_m_u"]),
        ("Ed x", p3["energy_ratio_ed_x"], p3["split_ratio_ed_x_over_rand"], p3["z_ed_x"]),
        ("Ed y", p3["energy_ratio_ed_y"], p3["split_ratio_ed_y_over_rand"], p3["z_ed_y"]),
        ("Hess x", p3["energy_ratio_h_x"], p3["split_ratio_h_x_over_rand"], p3["z_h_x"]),
    ]
    ymin_c, ymax_c = 0.85, 1.15
    for tick in [0.85, 0.90, 0.95, 1.00, 1.05, 1.10, 1.15]:
        yy = gy0 + gh - ((tick - ymin_c) / (ymax_c - ymin_c)) * gh
        cls = "axis" if abs(tick - 1.0) < 1e-6 else "grid"
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="{cls}"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{tick:.2f}x</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')
    sw_c = gw / len(models_c)
    for i, (lbl, er, sr, zv) in enumerate(models_c):
        cx = gx0 + (i + 0.5) * sw_c
        bw = sw_c * 0.28
        for off, val, col in [(-bw * 0.6, er, "#2563eb"), (bw * 0.6, sr, "#059669")]:
            y1 = gy0 + gh - ((val - ymin_c) / (ymax_c - ymin_c)) * gh
            y0 = gy0 + gh
            svg.append(f'<rect x="{cx+off-bw/2:.1f}" y="{y1:.1f}" width="{bw:.1f}" height="{y0-y1:.1f}" fill="{col}" rx="2"/>')
        svg.append(f'<text x="{cx:.1f}" y="{gy0+14}" text-anchor="middle" class="tick">Z={zv:+.2f}</text>')
        svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="note">{esc(lbl)}</text>')
    # Legend for Panel C
    svg.append(f'<rect x="{gx0+gw-188}" y="{gy0+gh-36}" width="182" height="30" fill="#ffffff" fill-opacity="0.92" stroke="#cbd5e1" rx="4"/>')
    svg.append(f'<rect x="{gx0+gw-180}" y="{gy0+gh-28}" width="10" height="8" fill="#2563eb"/>')
    svg.append(f'<text x="{gx0+gw-166}" y="{gy0+gh-21}" class="tick">E_+/E_Sidon</text>')
    svg.append(f'<rect x="{gx0+gw-92}" y="{gy0+gh-28}" width="10" height="8" fill="#059669"/>')
    svg.append(f'<text x="{gx0+gw-78}" y="{gy0+gh-21}" class="tick">2-Split/Rand</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Normalized ratio vs random subgroup null (64k smoothness pts, 0/40 S_3 deg drops)</text>')

    # -------------------------------------------------------------------------
    # PANEL D: Live 4-Model E2E ECDLP Scaling (log2 fmul vs bit-size 12b..18b)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Live 4-Model E2E ECDLP: &lt;-1&gt;-Rho vs S_3 m=2 IC (192/192 Verified)</text>'
    )
    gx0, gy0, gw, gh = px + 62, py + 44, pw - 86, ph - 94
    bits_list = [12, 14, 16, 18]
    xmin_d, xmax_d = 11.5, 18.5
    ymin_d, ymax_d = 7.5, 17.5

    def map_d(b: float, lf: float) -> tuple[float, float]:
        x = gx0 + ((b - xmin_d) / (xmax_d - xmin_d)) * gw
        y = gy0 + gh - ((lf - ymin_d) / (ymax_d - ymin_d)) * gh
        return x, y

    for b in bits_list:
        xx, _ = map_d(b, ymin_d)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{b}b</text>')
    for lf in [8, 10, 12, 14, 16]:
        _, yy = map_d(xmin_d, lf)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{lf}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    series = [
        ("ic_hessian", "IC Hess (a=0.644)", "#9333ea", "4,2"),
        ("ic_weierstrass", "IC SW (a=0.641)", "#dc2626", "4,2"),
        ("ic_edwards", "IC Ed (a=0.644)", "#ea580c", "4,2"),
        ("ic_montgomery", "IC Mont (a=0.653)", "#d97706", "4,2"),
        ("rho_weierstrass", "Rho SW (a=0.534)", "#475569", ""),
        ("rho_edwards", "Rho Ed (a=0.614)", "#2563eb", ""),
        ("rho_montgomery", "Rho Mont (a=0.490)", "#059669", ""),
    ]
    for key, _lbl, col, dash in series:
        pts = [map_d(b, math.log2(p4[key][f"fmul_{b}b"])) for b in bits_list]
        d_str = " ".join(f"{'M' if i == 0 else 'L'}{x:.1f},{y:.1f}" for i, (x, y) in enumerate(pts))
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(f'<path d="{d_str}" fill="none" stroke="{col}" stroke-width="1.9"{da}/>')
        for x, y in pts:
            svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.0" fill="{col}"/>')

    lx, ly = gx0 + 6, gy0 + 4
    svg.append(f'<rect x="{lx}" y="{ly}" width="166" height="106" fill="#ffffff" fill-opacity="0.93" stroke="#cbd5e1" rx="4"/>')
    for i, (_key, lbl, col, dash) in enumerate(series):
        yy = ly + 13 + i * 14
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(f'<line x1="{lx+8}" y1="{yy-2}" x2="{lx+24}" y2="{yy-2}" stroke="{col}" stroke-width="2.0"{da}/>')
        svg.append(f'<text x="{lx+30}" y="{yy+1}" class="tick">{esc(lbl)}</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Field bits b (y = log2 mean F_p-muls; O(1) shift only, 0 sub-rho escape)</text>')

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
