#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-archimedean-agm-complex-torus/results.json.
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
        (repo_root / "benchmarks" / "20261225-prime-archimedean-agm-complex-torus" / "results.json").read_text()
    )

    p1c = data["panel1_controls"]["control_1c"]
    p2s = data["panel2_lift_audit"]["summary"]
    p3s = data["panel3_small_arc"]["summary"]
    p3_rows = data["panel3_small_arc"]["curves"]

    W, H = 1120, 760
    svg = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 15.8px; font-weight: 700; }
  .subtitle { font-size: 9.6px; fill: #475569; }
  .ptitle { font-size: 11.8px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 9.0px; fill: #475569; }
  .lbl { font-size: 9.6px; font-weight: 600; fill: #334155; }
  .note { font-size: 8.6px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>""",
        f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>',
        '<text x="24" y="27" class="title">Wave 63A: Archimedean Real/Complex Torus Lifting (Gauss AGM + Carlson R_F) vs Mod-p Slope Wraparound</text>',
        (
            '<text x="24" y="44" class="subtitle">'
            'PRIME-ARCHIMEDEAN-AGM-COMPLEX-TORUS-20261225 | P1: 4,800/4,800 E(R) + 60/60 E(Q) O(1) | '
            'P2: 24 E(F_p) curves x 3 lifts (73,728 pairs) | '
            'P3: 65,536 yield trials + 64/64 cold solves | P4: 80 Lean 4 theorems (0 sorry) [pcc:unverified]</text>'
        ),
    ]

    panels = [
        (20, 56, 530, 330),
        (570, 56, 530, 330),
        (20, 404, 530, 336),
        (570, 404, 530, 336),
    ]
    for x, y, w, h in panels:
        svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" class="card"/>')

    def poly_path(pts, color, width="2.0", dash=""):
        d = " ".join(f"{'M' if i == 0 else 'L'}{x:.1f},{y:.1f}" for i, (x, y) in enumerate(pts))
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(f'<path d="{d}" fill="none" stroke="{color}" stroke-width="{width}"{da}/>')

    # -------------------------------------------------------------------------
    # PANEL A: Control 1C - 37a1 Integral-to-Rational Mod-p Decoupling
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Control 1C: 37a1 Mod-p Torus Error vs Multiple m (16 Primes)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 42, pw - 78, ph - 88
    xmin, xmax = 0.5, 20.5
    ymin, ymax = -0.02, 0.52

    def map_a(xv: float, yv: float):
        return (
            gx0 + (xv - xmin) / (xmax - xmin) * gw,
            gy0 + gh - (yv - ymin) / (ymax - ymin) * gh,
        )

    for yv in [0.0, 0.1, 0.2, 0.25, 0.3, 0.4, 0.5]:
        _, yy = map_a(1, yv)
        if abs(yv - 0.25) < 1e-6:
            svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" stroke="#dc2626" stroke-width="1.1" stroke-dasharray="4,3"/>')
            svg.append(f'<text x="{gx0+gw-2}" y="{yy-4:.1f}" text-anchor="end" class="note" style="fill:#dc2626">Uniform circle noise (0.25)</text>')
        else:
            svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
            svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv:.1f}</text>')
    for xv in [1, 4, 6, 7, 10, 15, 20]:
        xx, _ = map_a(xv, 0)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}</text>')

    # Vertical transition line at m = 6.5 (d = 1 -> d = 3)
    x_tr, _ = map_a(6.5, 0)
    svg.append(f'<line x1="{x_tr:.1f}" y1="{gy0}" x2="{x_tr:.1f}" y2="{gy0+gh}" stroke="#0f766e" stroke-width="1.2" stroke-dasharray="3,2"/>')
    svg.append(f'<text x="{x_tr-4:.1f}" y="{gy0+14}" text-anchor="end" class="note" style="fill:#059669;font-weight:600">d=1 exact (0.000)</text>')
    svg.append(f'<text x="{x_tr+5:.1f}" y="{gy0+14}" class="note" style="fill:#dc2626;font-weight:600">d&gt;1 wraparound jump</text>')

    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    pts_a = []
    for row in p1c["multiples"]:
        m = row["m"]
        err = row["mean_err"]
        xx, yy = map_a(m, err)
        pts_a.append((xx, yy))
    poly_path(pts_a, "#1d4ed8", "1.7")
    for row in p1c["multiples"]:
        xx, yy = map_a(row["m"], row["mean_err"])
        col = "#059669" if row["is_integral"] else "#dc2626"
        svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="3.6" fill="{col}" stroke="#ffffff" stroke-width="0.8"/>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Multiple m of generator P_0 = (0, 4) on 37a1: Y^2 = X^3 - 16X + 16</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" transform="rotate(-90 {px+16},{gy0+gh/2:.1f})" class="lbl">Mean |u_modp - u_true|</text>')

    # -------------------------------------------------------------------------
    # PANEL B: Panel 2 - Pooled Z-Scores Across 3 Real-Lift Schemes (24 Curves)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Panel 2: Pooled Stouffer Z Across 24 E(F_p) Curves &amp; 3 Lift Schemes</text>'
    )
    gx0, gy0, gw, gh = px + 150, py + 42, pw - 172, ph - 88
    xmin_b, xmax_b = -3.2, 3.2

    def map_bx(v: float):
        return gx0 + (v - xmin_b) / (xmax_b - xmin_b) * gw

    # Shade +/-2.0 null band and Bonferroni +/-2.77 lines
    x_m2, x_p2 = map_bx(-2.0), map_bx(2.0)
    svg.append(f'<rect x="{x_m2:.1f}" y="{gy0}" width="{x_p2-x_m2:.1f}" height="{gh}" fill="#ecfdf5" opacity="0.85"/>')
    for xv in [-2.77, -2.0, -1.0, 0.0, 1.0, 2.0, 2.77]:
        xx = map_bx(xv)
        if abs(abs(xv) - 2.77) < 0.05:
            svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" stroke="#dc2626" stroke-width="1.0" stroke-dasharray="3,2"/>')
        elif xv == 0.0:
            svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" stroke="#334155" stroke-width="1.0"/>')
        else:
            svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        if xv in (-2.0, -1.0, 0.0, 1.0, 2.0):
            svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv:+.0f}</text>')
    svg.append(f'<text x="{map_bx(2.77):.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick" style="fill:#dc2626">+2.8</text>')
    svg.append(f'<text x="{map_bx(-2.77):.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick" style="fill:#dc2626">-2.8</text>')

    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    metrics_b = [
        ("Hom. Circ Corr", "pooled_z_hom_corr"),
        ("Rayleigh Rank", "pooled_z_rayleigh_rank"),
        ("Rayleigh Raw", "pooled_z_rayleigh_raw"),
        ("DLog Circ Corr", "pooled_z_dlog_circ"),
        ("MI(u([k]G), k)", "pooled_z_mi"),
        ("512-pt FWHT Peak", "pooled_z_fwht"),
    ]
    scheme_styles = [
        ("centered", "#2563eb", -6.0),
        ("positive", "#d97706", 0.0),
        ("normalized", "#059669", 6.0),
    ]
    step_y = gh / (len(metrics_b) + 0.5)
    for idx, (mlbl, mkey) in enumerate(metrics_b):
        yc = gy0 + (idx + 0.75) * step_y
        svg.append(f'<text x="{gx0-8}" y="{yc+3:.1f}" text-anchor="end" class="note">{esc(mlbl)}</text>')
        for sname, col, dy in scheme_styles:
            zv = p2s["schemes"][sname][mkey]
            xz = map_bx(zv)
            x0 = map_bx(0.0)
            svg.append(f'<line x1="{x0:.1f}" y1="{yc+dy:.1f}" x2="{xz:.1f}" y2="{yc+dy:.1f}" stroke="{col}" stroke-width="2.0"/>')
            svg.append(f'<circle cx="{xz:.1f}" cy="{yc+dy:.1f}" r="3.2" fill="{col}" stroke="#ffffff" stroke-width="0.6"/>')

    # Legend top-right inside panel B
    lx = gx0 + 6
    ly = gy0 + 10
    for i, (sname, col, _) in enumerate(scheme_styles):
        svg.append(f'<circle cx="{lx + i*92}" cy="{ly}" r="3.4" fill="{col}"/>')
        svg.append(f'<text x="{lx + i*92 + 7}" y="{ly+3}" class="note">{sname}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Pooled Stouffer Z vs 200-perm null (red = Bonferroni +/-2.77)</text>')

    # -------------------------------------------------------------------------
    # PANEL C: Panel 3A - Small-Arc B_agm vs Random B_rand m=2 Relation Yield
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Panel 3A: Small-Arc B_agm vs Random m=2 Relation Yield (16 Curves)</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 42, pw - 80, ph - 88
    xmin_c, xmax_c = 11.5, 18.5
    ymin_c, ymax_c = 0.80, 0.94

    def map_c(xv: float, yv: float):
        return (
            gx0 + (xv - xmin_c) / (xmax_c - xmin_c) * gw,
            gy0 + gh - (yv - ymin_c) / (ymax_c - ymin_c) * gh,
        )

    for yv in [0.80, 0.84, 0.8647, 0.88, 0.92]:
        _, yy = map_c(12, yv)
        if abs(yv - 0.8647) < 1e-3:
            svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" stroke="#64748b" stroke-width="1.1" stroke-dasharray="4,3"/>')
            svg.append(f'<text x="{gx0+gw-2}" y="{yy-4:.1f}" text-anchor="end" class="note">Theory 1 - e^-2 = 0.8647</text>')
        else:
            svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
            svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv:.2f}</text>')
    for xv in [12, 13, 14, 15, 16, 17, 18]:
        xx, _ = map_c(xv, ymin_c)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    for r in p3_rows:
        b = r["bits"] + (0.12 if r["idx"] % 2 == 1 else -0.12)
        xa, ya = map_c(b, r["agm_yield"])
        xr, yr = map_c(b, r["rand_yield"])
        svg.append(f'<line x1="{xa:.1f}" y1="{ya:.1f}" x2="{xr:.1f}" y2="{yr:.1f}" stroke="#cbd5e1" stroke-width="1.2"/>')
        svg.append(f'<circle cx="{xr:.1f}" cy="{yr:.1f}" r="3.6" fill="#64748b" opacity="0.85"/>')
        svg.append(f'<circle cx="{xa:.1f}" cy="{ya:.1f}" r="3.8" fill="#2563eb" stroke="#ffffff" stroke-width="0.7"/>')

    svg.append(f'<circle cx="{gx0+14}" cy="{gy0+14}" r="3.8" fill="#2563eb"/>')
    svg.append(f'<text x="{gx0+22}" y="{gy0+17}" class="note">B_agm small-arc (mean {p3s["agm_yield"]:.4f})</text>')
    svg.append(f'<circle cx="{gx0+14}" cy="{gy0+29}" r="3.6" fill="#64748b"/>')
    svg.append(f'<text x="{gx0+22}" y="{gy0+32}" class="note">B_rand matched (mean {p3s["rand_yield"]:.4f}, ratio {p3s["yield_ratio"]:.4f}, Z={p3s["pooled_z_yield"]:+.2f})</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Curve prime bit-length (4,096 targets/curve = 65,536 trials)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" transform="rotate(-90 {px+16},{gy0+gh/2:.1f})" class="lbl">m = 2 Relation Yield</text>')

    # -------------------------------------------------------------------------
    # PANEL D: Panel 3B - Cold Solve Scaling (agm_arc_m2_ic vs Pollard rho W=16)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Panel 3B: Cold Solve ops30 Scaling (64/64 Verified, 12..18b)</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 42, pw - 80, ph - 88
    xmin_d, xmax_d = 11.4, 18.4
    ymin_d, ymax_d = 11.0, 17.2

    def map_d(lx: float, ly: float):
        return (
            gx0 + (lx - xmin_d) / (xmax_d - xmin_d) * gw,
            gy0 + gh - (ly - ymin_d) / (ymax_d - ymin_d) * gh,
        )

    for yv in [11, 12, 13, 14, 15, 16, 17]:
        _, yy = map_d(12, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [12, 13, 14, 15, 16, 17, 18]:
        xx, _ = map_d(xv, ymin_d)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    o_agm = p3s["ols_ops30_agm_ic"]
    o_rho = p3s["ols_ops30_rho_w16"]
    poly_path(
        [map_d(11.7, o_agm["intercept"] + o_agm["slope"] * 11.7),
         map_d(18.0, o_agm["intercept"] + o_agm["slope"] * 18.0)],
        "#dc2626", "1.8", "5,3"
    )
    poly_path(
        [map_d(11.7, o_rho["intercept"] + o_rho["slope"] * 11.7),
         map_d(18.0, o_rho["intercept"] + o_rho["slope"] * 18.0)],
        "#059669", "1.8", "5,3"
    )

    for r in p3_rows:
        lx = math.log2(r["order"])
        xa, ya = map_d(lx, math.log2(r["agm_mean_ops30"]))
        xr, yr = map_d(lx, math.log2(r["rho_mean_ops30"]))
        svg.append(f'<circle cx="{xa:.1f}" cy="{ya:.1f}" r="3.8" fill="#dc2626" stroke="#ffffff" stroke-width="0.7"/>')
        svg.append(f'<circle cx="{xr:.1f}" cy="{yr:.1f}" r="3.8" fill="#059669" stroke="#ffffff" stroke-width="0.7"/>')

    svg.append(f'<circle cx="{gx0+14}" cy="{gy0+14}" r="3.8" fill="#dc2626"/>')
    svg.append(f'<text x="{gx0+22}" y="{gy0+17}" class="note">agm_arc_m2_ic (wall slope {p3s["ols_wall_agm_ic"]["slope"]:.3f}, 144.1 KiB, slower 16/16)</text>')
    svg.append(f'<circle cx="{gx0+14}" cy="{gy0+29}" r="3.8" fill="#059669"/>')
    svg.append(f'<text x="{gx0+22}" y="{gy0+32}" class="note">pollard_rho_w16 (1.39 KiB RAM; 18b: 1.79x ops30, 4.84x faster wall)</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">log2(group order N) across 16 prime-order curves</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" transform="rotate(-90 {px+16},{gy0+gh/2:.1f})" class="lbl">Mean ops30 (log2)</text>')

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
