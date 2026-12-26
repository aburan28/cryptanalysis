#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-dickman-smoothness-fpstar-vs-ec-lift/results.json.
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
            / "20261225-prime-dickman-smoothness-fpstar-vs-ec-lift"
            / "results.json"
        ).read_text()
    )

    p1_sum = data["panel1_summary"]
    p1_rows = data["panel1_rows"]
    p2_sum = data["panel2_summary"]
    p2_cells = data["panel2_smooth_cells"]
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
  .title { font-size: 16px; font-weight: 700; }
  .subtitle { font-size: 9.6px; fill: #4a5568; }
  .ptitle { font-size: 12px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 9.3px; fill: #475569; }
  .lbl { font-size: 9.8px; font-weight: 600; fill: #334155; }
  .note { font-size: 8.9px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')
    svg.append(
        '<text x="22" y="26" class="title">Wave 70C: Prime-Field F_p* Dickman rho(u) Smoothness &amp; L_p[1/2] IC vs E(F_p) Non-Homomorphic Lift Obstruction</text>'
    )
    svg.append(
        f'<text x="22" y="43" class="subtitle">'
        f'PRIME-DICKMAN-SMOOTHNESS-FPSTAR-VS-EC-LIFT-20261225 | P1: 108/108 F_p* solves (34b IC 13.4x/24.3x over rho) | '
        f'P2: 140k hom triples (100% vs 0.000%) | P3: 106/106 4-way solves | 106 Lean 4 thms (0 sorry) [pcc:unverified]</text>'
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
    # PANEL A: Panel 1 Live F_p* L_p[1/2] IC vs F_p* Pollard Rho (18..34b)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+21}" class="ptitle">A. Positive Control: Live F_p* L_p[1/2] IC Crushes F_p* Rho (18..34b)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 36, pw - 78, ph - 88
    xmin_a, xmax_a = 17.5, 34.5
    ymin_a, ymax_a = 8.0, 18.5

    def map_a(b: float, lg: float):
        xx = gx0 + (b - xmin_a) / (xmax_a - xmin_a) * gw
        yy = gy0 + gh - (lg - ymin_a) / (ymax_a - ymin_a) * gh
        return xx, yy

    for yv in [8, 10, 12, 14, 16, 18]:
        _, yy = map_a(18, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for bv in [18, 20, 22, 24, 26, 28, 30, 32, 34]:
        xx, _ = map_a(bv, 8)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{bv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    series_a = [
        ("rho_mean_ops", "#dc2626", f'F_p* W=16 Rho (slope {p1_sum["rho_ols_slope"]:.3f})', "circle"),
        ("direct_mean_ops", "#2563eb", f'F_p* IC Direct 1LP (slope {p1_sum["direct_ols_slope"]:.3f}, 34b {p1_sum["speedup_34b_direct"]:.1f}x)', "rect"),
        ("ratrec_mean_ops", "#059669", f'F_p* IC RatRec 1LP (slope {p1_sum["ratrec_ols_slope"]:.3f}, 34b {p1_sum["speedup_34b_ratrec"]:.1f}x)', "circle"),
    ]
    for key, col, _, shape in series_a:
        pts = []
        for r in p1_rows:
            xx, yy = map_a(r["bits"], math.log2(r[key]))
            pts.append(f"{xx:.1f},{yy:.1f}")
            if shape == "circle":
                svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="3.8" fill="{col}" stroke="#fff" stroke-width="0.7"/>')
            else:
                svg.append(f'<rect x="{xx-3.2:.1f}" y="{yy-3.2:.1f}" width="6.4" height="6.4" fill="{col}" stroke="#fff" stroke-width="0.7"/>')
        svg.append(f'<polyline points="{" ".join(pts)}" fill="none" stroke="{col}" stroke-width="2.1"/>')

    # Annotate 34b speedup arrow
    x34, y_rho34 = map_a(34, math.log2(p1_rows[-1]["rho_mean_ops"]))
    _, y_rat34 = map_a(34, math.log2(p1_rows[-1]["ratrec_mean_ops"]))
    svg.append(f'<line x1="{x34-10:.1f}" y1="{y_rho34+4:.1f}" x2="{x34-10:.1f}" y2="{y_rat34-4:.1f}" stroke="#059669" stroke-width="1.6" stroke-dasharray="3,2"/>')
    svg.append(f'<text x="{x34-14:.1f}" y="{(y_rho34+y_rat34)/2+3:.1f}" text-anchor="end" class="note" style="fill:#047857;font-weight:700">24.3x faster</text>')

    svg.append(f'<rect x="{gx0+8}" y="{gy0+4}" width="286" height="50" fill="#fff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    for idx, (_, col, lbl, _) in enumerate(series_a):
        ly = gy0 + 16 + idx * 14
        svg.append(f'<line x1="{gx0+14}" y1="{ly-3}" x2="{gx0+28}" y2="{ly-3}" stroke="{col}" stroke-width="2.2"/>')
        svg.append(f'<text x="{gx0+33}" y="{ly}" class="note">{lbl}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Safe-prime bit-length b (p = 2q + 1, 36/36 targets verified)</text>')
    svg.append(f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Total group + LA ops (log2 scale)</text>')

    # -------------------------------------------------------------------------
    # PANEL B: Panel 2 Dickman rho(u) Constant vs E(F_p) m=2 Group Decay (16..28b)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+21}" class="ptitle">B. Constant Dickman rho(u) vs Exponential E(F_p) m=2 Decay (16..28b)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 36, pw - 78, ph - 88
    xmin_b, xmax_b = 15.5, 28.5
    ymin_b, ymax_b = -5.0, -0.3

    def map_b(b: float, log10v: float):
        xx = gx0 + (b - xmin_b) / (xmax_b - xmin_b) * gw
        yy = gy0 + gh - (log10v - ymin_b) / (ymax_b - ymin_b) * gh
        return xx, yy

    for yv, lbl in [(-1, "10^-1"), (-2, "10^-2"), (-3, "10^-3"), (-4, "10^-4"), (-5, "10^-5")]:
        _, yy = map_b(16, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{lbl}</text>')
    for bv in [16, 18, 20, 22, 24, 26, 28]:
        xx, _ = map_b(bv, -5)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{bv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Reference Dickman horizontal lines for u=3 and u=4
    for u_val, rho_val, col in [(3, 0.048608, "#2563eb"), (4, 0.004911, "#7c3aed")]:
        _, yr = map_b(16, math.log10(rho_val))
        svg.append(f'<line x1="{gx0}" y1="{yr:.1f}" x2="{gx0+gw}" y2="{yr:.1f}" stroke="{col}" stroke-width="1.0" stroke-dasharray="4,3" opacity="0.55"/>')

    # Plot F_p* Z-smooth (u=3,4), EC x([k]G) mirage (u=3,4), and true E(F_p) m=2 group smoothness (u=3,4)
    for u_val, col_z, col_m2 in [(3, "#2563eb", "#dc2626"), (4, "#7c3aed", "#d97706")]:
        sub = [c for c in p2_cells if c["u"] == u_val]
        pts_fp = []
        pts_ec = []
        pts_m2 = []
        for c in sub:
            xf, yf = map_b(c["bits"], math.log10(c["fpstar_rate"]))
            xe, ye = map_b(c["bits"], math.log10(c["ec_coord_rate"]))
            xm, ym = map_b(c["bits"], math.log10(max(c["ec_m2_existential_theory"], 1e-6)))
            pts_fp.append(f"{xf:.1f},{yf:.1f}")
            pts_ec.append(f"{xe:.1f},{ye:.1f}")
            pts_m2.append(f"{xm:.1f},{ym:.1f}")
            svg.append(f'<circle cx="{xf:.1f}" cy="{yf:.1f}" r="3.4" fill="{col_z}"/>')
            svg.append(f'<circle cx="{xe:.1f}" cy="{ye:.1f}" r="5.0" fill="none" stroke="{col_z}" stroke-width="1.1"/>')
            svg.append(f'<rect x="{xm-3.0:.1f}" y="{ym-3.0:.1f}" width="6.0" height="6.0" fill="{col_m2}" stroke="#fff" stroke-width="0.6"/>')
        svg.append(f'<polyline points="{" ".join(pts_fp)}" fill="none" stroke="{col_z}" stroke-width="1.8"/>')
        svg.append(f'<polyline points="{" ".join(pts_m2)}" fill="none" stroke="{col_m2}" stroke-width="2.0" stroke-dasharray="5,2"/>')

    # Annotate 28b chasm for u=3 (56.8x) and u=4 (139.3x)
    x28, y_u4_m2 = map_b(28, math.log10(3.5e-5))
    svg.append(f'<text x="{x28-6:.1f}" y="{y_u4_m2-8:.1f}" text-anchor="end" class="note" style="fill:#b45309;font-weight:700">u=4: 139x below rho(4) at 28b</text>')
    _, y_u3_m2 = map_b(28, math.log10(8.6e-4))
    svg.append(f'<text x="{x28-6:.1f}" y="{y_u3_m2-7:.1f}" text-anchor="end" class="note" style="fill:#b91c1c;font-weight:700">u=3: 57x below rho(3) at 28b</text>')

    svg.append(f'<rect x="{gx0+8}" y="{gy0+4}" width="290" height="64" fill="#fff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    for idx, (col, txt) in enumerate([
        ("#2563eb", "u=3: F_p* Z-smooth &amp; EC x([k]G) mirage (~0.06, ratio 1.00x)"),
        ("#7c3aed", "u=4: F_p* Z-smooth &amp; EC x([k]G) mirage (~0.01, ratio 1.00x)"),
        ("#dc2626", f'u=3: True E(F_p) m=2 group smooth (slope {p2_sum["ec_m2_exist_slope_u3"]:.3f})'),
        ("#d97706", f'u=4: True E(F_p) m=2 group smooth (slope {p2_sum["ec_m2_exist_slope_u4"]:.3f})'),
    ]):
        ly = gy0 + 16 + idx * 14
        svg.append(f'<line x1="{gx0+14}" y1="{ly-3}" x2="{gx0+28}" y2="{ly-3}" stroke="{col}" stroke-width="2.1"/>')
        svg.append(f'<text x="{gx0+33}" y="{ly}" class="note">{txt}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime bit-length b (same safe prime p for F_p* &amp; E(F_p))</text>')
    svg.append(f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Smoothness density (log10 scale)</text>')

    # -------------------------------------------------------------------------
    # PANEL C: Panel 2 Missing Axiom — Homomorphism & Prime-Divisor Inheritance
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+21}" class="ptitle">C. Exact Missing Axiom: Homomorphic Consistency (140,000 Triples)</text>'
    )
    gx0, gy0, gw, gh = px + 60, py + 42, pw - 86, ph - 102

    bars = [
        ("F_p* Mul Hom", 1.0, 1.0, "#059669", "100.0%"),
        ("F_p* Z-Lift", 1.0, 1.0, "#2563eb", "100.0%"),
        ("EC x(P+Q)=xP*xQ", p2_sum["ec_mul_hom_rate"], 0.0, "#dc2626", "0.000%"),
        ("EC x(P+Q)=xP+xQ", p2_sum["ec_add_hom_rate"], 0.0, "#dc2626", "0.0007%"),
        ("EC 2|x(P+Q)|2|g", p2_sum["ec_gcd2_rate"], 0.50, "#d97706", f'{p2_sum["ec_gcd2_rate"]*100:.1f}%'),
        ("EC 3|x(P+Q)|3|g", p2_sum["ec_gcd3_rate"], 1.0 / 3.0, "#d97706", f'{p2_sum["ec_gcd3_rate"]*100:.1f}%'),
        ("EC 5|x(P+Q)|5|g", p2_sum["ec_gcd5_rate"], 0.20, "#d97706", f'{p2_sum["ec_gcd5_rate"]*100:.1f}%'),
    ]

    for yv in [0.0, 0.25, 0.50, 0.75, 1.0]:
        yy = gy0 + gh - yv * gh
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{int(yv*100)}%</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    bw = gw / len(bars)
    for idx, (lbl, val, null_v, col, txt) in enumerate(bars):
        bx = gx0 + idx * bw + bw * 0.18
        w_bar = bw * 0.64
        bh = max(val * gh, 2.0)
        by = gy0 + gh - bh
        svg.append(f'<rect x="{bx:.1f}" y="{by:.1f}" width="{w_bar:.1f}" height="{bh:.1f}" fill="{col}" rx="2"/>')
        svg.append(f'<text x="{bx+w_bar/2:.1f}" y="{by-5:.1f}" text-anchor="middle" class="note" style="font-weight:700">{txt}</text>')
        if idx >= 4:
            # Draw dashed random 1/ell expectation marker
            ny = gy0 + gh - null_v * gh
            svg.append(f'<line x1="{bx-3:.1f}" y1="{ny:.1f}" x2="{bx+w_bar+3:.1f}" y2="{ny:.1f}" stroke="#0f172a" stroke-width="1.5" stroke-dasharray="3,2"/>')
        # Two-line or rotated short label
        svg.append(f'<text x="{bx+w_bar/2:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick" style="font-size:8.1px">{lbl}</text>')

    svg.append(
        f'<text x="{gx0+gw/2:.1f}" y="{py+ph-28}" text-anchor="middle" class="note" style="fill:#475569">'
        f'Dashed black bars on right = random null 1/ell (50.0%, 33.3%, 20.0%): zero Z-factor inheritance on E(F_p)</text>'
    )
    svg.append(
        f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">'
        f'Homomorphism &amp; Prime-Divisor Inheritance Tests (16..28b, 140,000 triples)</text>'
    )
    svg.append(f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Observed Consistency Rate (%)</text>')

    # -------------------------------------------------------------------------
    # PANEL D: Panel 3 Unified 4-Way Crossover Benchmark (14..34b)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+21}" class="ptitle">D. Unified 4-Way Live Verified Crossover (14..34b, ops30 vs b)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 36, pw - 78, ph - 88
    xmin_d, xmax_d = 13.5, 34.5
    ymin_d, ymax_d = 7.0, 24.0

    def map_d(b: float, lg: float):
        xx = gx0 + (b - xmin_d) / (xmax_d - xmin_d) * gw
        yy = gy0 + gh - (lg - ymin_d) / (ymax_d - ymin_d) * gh
        return xx, yy

    for yv in [8, 11, 14, 17, 20, 23]:
        _, yy = map_d(14, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for bv in [14, 16, 18, 20, 22, 24, 26, 28, 30, 32, 34]:
        xx, _ = map_d(bv, 7)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{bv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    series_d = [
        ("ec_ic_m2_ops30", "#dc2626", f'E(F_p) m=2 Table IC (slope {p3_sum["slope_ec_ic_m2_ops30"]:.3f}, 30b 24.5x &gt; rho)', "rect"),
        ("ec_rho_ops30", "#d97706", f'E(F_p) W=16 Pollard Rho (slope {p3_sum["slope_ec_rho_ops30"]:.3f})', "circle"),
        ("fpstar_rho_ops30", "#7c3aed", f'F_p* W=16 Pollard Rho (slope {p3_sum["slope_fpstar_rho_ops30"]:.3f})', "circle"),
        ("fpstar_ic_direct_ops30", "#2563eb", f'F_p* L_p[1/2] Direct IC (slope {p3_sum["slope_fpstar_ic_direct_ops30"]:.3f})', "rect"),
        ("fpstar_ic_ratrec_ops30", "#059669", f'F_p* L_p[1/2] RatRec IC (slope {p3_sum["slope_fpstar_ic_ratrec_ops30"]:.3f}, 34b 21.9x &lt; rho)', "circle"),
    ]
    for key, col, _, shape in series_d:
        pts = []
        for r in p3_rows:
            val = r[key]
            if val is None:
                continue
            xx, yy = map_d(r["bits"], math.log2(val))
            pts.append(f"{xx:.1f},{yy:.1f}")
            if shape == "circle":
                svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="3.4" fill="{col}" stroke="#fff" stroke-width="0.6"/>')
            else:
                svg.append(f'<rect x="{xx-2.9:.1f}" y="{yy-2.9:.1f}" width="5.8" height="5.8" fill="{col}" stroke="#fff" stroke-width="0.6"/>')
        svg.append(f'<polyline points="{" ".join(pts)}" fill="none" stroke="{col}" stroke-width="2.0"/>')

    svg.append(f'<rect x="{gx0+6}" y="{gy0+3}" width="318" height="76" fill="#fff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    for idx, (_, col, lbl, _) in enumerate(series_d):
        ly = gy0 + 15 + idx * 14
        svg.append(f'<line x1="{gx0+12}" y1="{ly-3}" x2="{gx0+26}" y2="{ly-3}" stroke="{col}" stroke-width="2.1"/>')
        svg.append(f'<text x="{gx0+31}" y="{ly}" class="note">{lbl}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime bit-length b (106/106 live verified solves)</text>')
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
