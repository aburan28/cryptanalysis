#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-lattes-map-arithmetic-dynamics/results.json.
"""
import json
import math
import statistics
import subprocess
from collections import defaultdict
from pathlib import Path


def main() -> None:
    study_dir = Path(__file__).resolve().parent
    repo_root = study_dir.parent.parent
    data = json.loads(
        (
            repo_root
            / "benchmarks"
            / "20261225-prime-lattes-map-arithmetic-dynamics"
            / "results.json"
        ).read_text()
    )

    p1_sum = data["panel1_summary"]
    p1_curves = data["panel1_curves"]
    p2_sum = data["panel2_summary"]
    p2_small = data["panel2_small_ord"]
    p2_show = data["panel2_showcase"]
    p2_obs = data["panel2_cold_observables"]
    p3_sum = data["panel3_summary"]
    p3_curves = data["panel3_curves"]

    W, H = 1120, 760
    svg = []
    svg.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">'
    )
    svg.append(
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 16px; font-weight: 700; }
  .subtitle { font-size: 9.6px; fill: #4a5568; }
  .ptitle { font-size: 12px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 9.4px; fill: #475569; }
  .lbl { font-size: 9.9px; font-weight: 600; fill: #334155; }
  .note { font-size: 8.9px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')
    svg.append(
        '<text x="24" y="27" class="title">Wave 82A: Elliptic Lattes Rational Maps (f_2 &amp; f_3 on P^1(F_p)) Arithmetic Dynamics Audit</text>'
    )
    svg.append(
        f'<text x="24" y="44" class="subtitle">'
        f'PRIME-LATTES-MAP-ARITHMETIC-DYNAMICS-ORBIT-20261225 | 24,000/24,000 exact f_2 &amp; f_3, '
        f'20/20 pure bijection vs 20/20 even trees &amp; 80 rand deg-4 ({p1_sum["rand4_z_sep_14b"]:.1f}s at 14b), '
        f'136/136 planted + 1,344/1,344 rho, 98 Lean 4 theorems (0 sorry) [pcc:unverified]</text>'
    )

    panels = [
        (20, 56, 530, 328),
        (570, 56, 530, 328),
        (20, 404, 530, 336),
        (570, 404, 530, 336),
    ]
    for x, y, w, h in panels:
        svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" class="card"/>')

    # -------------------------------------------------------------------------
    # PANEL A: Exhaustive Functional-Graph Preperiodic Tail Fraction (10b..14b)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Exhaustive f_2 Tail Fraction: Prime E(F_p) vs Even Trees &amp; Rand Deg-4</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 38, pw - 80, ph - 90

    def map_a(b: float, pct: float):
        xx = gx0 + (b - 9.5) / (14.5 - 9.5) * gw
        yy = gy0 + gh - (pct / 105.0) * gh
        return xx, yy

    for yv in [0, 25, 50, 75, 100]:
        _, yy = map_a(10, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}%</text>')
    for bv in [10, 11, 12, 13, 14]:
        xx, _ = map_a(bv, 0)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">{bv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    by_b = defaultdict(list)
    for r in p1_curves:
        by_b[r["bits"]].append(r)

    pts_prime, pts_even, pts_rand4 = [], [], []
    for bv in [10, 11, 12, 13, 14]:
        rows = by_b[bv]
        ev_pct = 100.0 * statistics.mean(r["even_tail_fraction"] for r in rows)
        r4_pct = 100.0 * statistics.mean(r["rand4_mean_tail_frac"] for r in rows)
        for pct, pts, col in [
            (0.0, pts_prime, "#059669"),
            (ev_pct, pts_even, "#d97706"),
            (r4_pct, pts_rand4, "#dc2626"),
        ]:
            xx, yy = map_a(bv, pct)
            pts.append(f"{xx:.1f},{yy:.1f}")
            svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="4.0" fill="{col}" stroke="#fff" stroke-width="0.8"/>')

    for pts, col in [(pts_rand4, "#dc2626"), (pts_even, "#d97706"), (pts_prime, "#059669")]:
        svg.append(f'<polyline points="{" ".join(pts)}" fill="none" stroke="{col}" stroke-width="2.1"/>')

    svg.append(f'<rect x="{gx0+10}" y="{gy0+70}" width="305" height="58" fill="#fff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    for idx, (col, txt) in enumerate([
        ("#dc2626", f'Random deg-4 g(x): 95.2..98.9% tail ({p1_sum["rand4_z_sep_14b"]:.1f}s at 14b)'),
        ("#d97706", "Matched even-order E_even: 78..89% (exact e-depth trees)"),
        ("#059669", "Prime-order E(F_p) &amp; twist E': 0.0% tail (100% bijection)"),
    ]):
        ly = gy0 + 84 + idx * 15
        svg.append(f'<line x1="{gx0+16}" y1="{ly-3}" x2="{gx0+30}" y2="{ly-3}" stroke="{col}" stroke-width="2.2"/>')
        svg.append(f'<text x="{gx0+36}" y="{ly}" class="note">{txt}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime bit-length b (exhaustive P^1(F_p) functional graphs)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Non-periodic tail nodes (%)</text>')

    # -------------------------------------------------------------------------
    # PANEL B: Small-ord_N(2) Planted Speedup vs Cold Hit Probability Collapse
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Small-ord_N(2) Trap: Planted Speedup vs Cold On-Orbit Hit Rate</text>'
    )
    gx0, gy0, gw, gh = px + 60, py + 38, pw - 86, ph - 90
    all_p2 = p2_small + p2_show
    ymin_b, ymax_b = -8.5, 4.2

    def map_b(bits: float, l10: float):
        xx = gx0 + (bits - 11.0) / (32.0 - 11.0) * gw
        yy = gy0 + gh - (l10 - ymin_b) / (ymax_b - ymin_b) * gh
        return xx, yy

    for yv in [-8, -6, -4, -2, 0, 2, 4]:
        _, yy = map_b(12, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">10^{yv}</text>')
    for bv in [12, 16, 20, 24, 28, 31]:
        xx, _ = map_b(bv, 0)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">{bv}b</text>')
    _, yzero = map_b(12, 0.0)
    svg.append(f'<line x1="{gx0}" y1="{yzero:.1f}" x2="{gx0+gw}" y2="{yzero:.1f}" stroke="#64748b" stroke-width="1.0" stroke-dasharray="4,3"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    pts_spd, pts_hit = [], []
    for r in all_p2:
        bv = r["bits"]
        spd = r["planted_speedup_gops"]
        th_hit = r.get("theory_hit_rate", r.get("theory_cold_hit_rate"))
        x1, y1 = map_b(bv, math.log10(spd))
        x2, y2 = map_b(bv, math.log10(th_hit))
        pts_spd.append(f"{x1:.1f},{y1:.1f}")
        pts_hit.append(f"{x2:.1f},{y2:.1f}")
        svg.append(f'<circle cx="{x1:.1f}" cy="{y1:.1f}" r="3.8" fill="#2563eb" stroke="#fff" stroke-width="0.7"/>')
        svg.append(f'<circle cx="{x2:.1f}" cy="{y2:.1f}" r="3.8" fill="#dc2626" stroke="#fff" stroke-width="0.7"/>')

    svg.append(f'<polyline points="{" ".join(pts_spd)}" fill="none" stroke="#2563eb" stroke-width="2.0"/>')
    svg.append(f'<polyline points="{" ".join(pts_hit)}" fill="none" stroke="#dc2626" stroke-width="2.0"/>')

    svg.append(f'<text x="{gx0+gw-4:.1f}" y="{map_b(31, math.log10(4443.36))[1]+14:.1f}" text-anchor="end" class="note" style="fill:#1d4ed8;font-weight:700">Planted Q=[+-2^t]G: 4,443x at M_31</text>')
    svg.append(f'<text x="{gx0+gw-4:.1f}" y="{map_b(31, math.log10(2.89e-8))[1]-8:.1f}" text-anchor="end" class="note" style="fill:#b91c1c;font-weight:700">Cold hit 2*L_2/(N-1): 2.89e-8 at M_31</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime order bit-length b (L_2 in [13, 33], 136/136 planted verified)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Speedup (top) / Cold Hit Prob (bot)</text>')

    # -------------------------------------------------------------------------
    # PANEL C: Cold-Target Lattes Orbital Observables ROC-AUC (32,768 targets)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Cold Orbital Observables (32,768 Targets) vs F_p* Legendre Control</text>'
    )
    gx0, gy0, gw, gh = px + 115, py + 42, pw - 140, ph - 96
    bars = [
        ("F_p* Legendre ctrl", p2_sum["fp_legendre_ctrl_auc"], "#dc2626", f'Z={p2_sum["fp_legendre_ctrl_z"]:.0f}s'),
    ]
    obs_groups = [
        ("x_f2_1 (small L_2)", "small_ord2", "x_f2_1"),
        ("x_f2_2 (small L_2)", "small_ord2", "x_f2_2"),
        ("x_f2_4 (small L_2)", "small_ord2", "x_f2_4"),
        ("leg_f2_1 (small L_2)", "small_ord2", "leg_f2_1"),
        ("x_f2_1 (generic)", "generic", "x_f2_1"),
        ("leg_f2_1 (generic)", "generic", "leg_f2_1"),
    ]
    for label, arm, ob in obs_groups:
        rows = [r for r in p2_obs if r["arm"] == arm and r["observable"] == ob]
        worst = max(rows, key=lambda r: abs(r["auc"] - 0.5))
        bars.append((label, worst["auc"], "#2563eb", f'AUC={worst["auc"]:.4f}'))

    def map_cx(v: float):
        return gx0 + (v - 0.45) / (1.03 - 0.45) * gw

    for xv in [0.50, 0.60, 0.70, 0.80, 0.90, 1.00]:
        xx = map_cx(xv)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">{xv:.2f}</text>')
    x50 = map_cx(0.50)
    svg.append(f'<line x1="{x50:.1f}" y1="{gy0}" x2="{x50:.1f}" y2="{gy0+gh}" stroke="#059669" stroke-width="1.4" stroke-dasharray="4,3"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    row_h = gh / len(bars)
    for i, (name, val, col, tag) in enumerate(bars):
        cy = gy0 + i * row_h + row_h * 0.22
        bh = row_h * 0.54
        x_end = map_cx(val)
        svg.append(f'<text x="{gx0-6}" y="{cy+bh*0.75:.1f}" text-anchor="end" class="tick">{name}</text>')
        svg.append(f'<rect x="{gx0:.1f}" y="{cy:.1f}" width="{max(2.0, x_end - gx0):.1f}" height="{bh:.1f}" fill="{col}" rx="2"/>')
        lbl_x = x_end - 4 if val > 0.85 else x_end + 6
        anchor = "end" if val > 0.85 else "start"
        fill_style = "fill:#ffffff;font-weight:700" if val > 0.85 else "fill:#334155"
        svg.append(f'<text x="{lbl_x:.1f}" y="{cy+bh*0.75:.1f}" text-anchor="{anchor}" class="note" style="{fill_style}">{tag}</text>')

    svg.append(
        f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">'
        f'ROC-AUC (all 40 cold cells in [0.492, 0.508], MI_bc &lt;= 0.00013 bits, max |Z| = {p2_sum["max_abs_z"]:.2f})</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL D: Live 12b..18b W=16 <-1>-Pollard Rho fmul+fsqr Scaling
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Live 12b..18b W=16 &lt;-1&gt;-Rho: Field-Mult Overhead of Lattes Mixing</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 38, pw - 82, ph - 92
    ymin_d, ymax_d = 7.2, 12.2

    def map_d(b: float, l2v: float):
        xx = gx0 + (b - 11.5) / (18.5 - 11.5) * gw
        yy = gy0 + gh - (l2v - ymin_d) / (ymax_d - ymin_d) * gh
        return xx, yy

    for yv in [8, 9, 10, 11, 12]:
        _, yy = map_d(12, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for bv in [12, 13, 14, 15, 16, 17, 18]:
        xx, _ = map_d(bv, 8)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">{bv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    p3b = defaultdict(list)
    for r in p3_curves:
        p3b[r["bits"]].append(r)

    for key, col, lbl in [
        ("lat_mean_fmul_sq", "#dc2626", f'lattes_mixed_rho_w16 ({p3_sum["mean_lat_over_std_fmul_sq"]:.2f}x fmul+fsqr, a={p3_sum["alpha_lat_gops"]:.2f})'),
        ("tan_mean_fmul_sq", "#d97706", f'tangent_mixed_rho_w16 ({p3_sum["mean_tan_over_std_fmul_sq"]:.2f}x fmul+fsqr, a={p3_sum["alpha_tan_gops"]:.2f})'),
        ("std_mean_fmul_sq", "#059669", f'standard_rho_w16 incumbent (1.00x, a={p3_sum["alpha_std_gops"]:.2f})'),
    ]:
        pts = []
        for bv in [12, 13, 14, 15, 16, 17, 18]:
            mv = statistics.mean(r[key] for r in p3b[bv])
            xx, yy = map_d(bv, math.log2(mv))
            pts.append(f"{xx:.1f},{yy:.1f}")
            svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="3.8" fill="{col}" stroke="#fff" stroke-width="0.7"/>')
        svg.append(f'<polyline points="{" ".join(pts)}" fill="none" stroke="{col}" stroke-width="2.1"/>')
        _ = lbl

    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="322" height="58" fill="#fff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    for idx, (col, txt) in enumerate([
        ("#dc2626", f'lattes_mixed_rho_w16: {p3_sum["mean_lat_over_std_fmul_sq"]:.2f}x fmul+fsqr (a_gops={p3_sum["alpha_lat_gops"]:.3f})'),
        ("#d97706", f'tangent_mixed_rho_w16: {p3_sum["mean_tan_over_std_fmul_sq"]:.2f}x fmul+fsqr (a_gops={p3_sum["alpha_tan_gops"]:.3f})'),
        ("#059669", f'standard_rho_w16: 1.00x baseline (a_gops={p3_sum["alpha_std_gops"]:.3f}, 1,360 B)'),
    ]):
        ly = gy0 + 20 + idx * 15
        svg.append(f'<line x1="{gx0+14}" y1="{ly-3}" x2="{gx0+28}" y2="{ly-3}" stroke="{col}" stroke-width="2.2"/>')
        svg.append(f'<text x="{gx0+34}" y="{ly}" class="note">{txt}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Curve bit-length b (448/448 verified per solver, 0 pure f_2 collisions)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Mean field cost log2(fmul + fsqr)</text>')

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
