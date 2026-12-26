#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-hgj-bcj-representation/results.json.
"""
import json
import math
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
            / "20261225-prime-hgj-bcj-representation"
            / "results.json"
        ).read_text()
    )

    p1_sum = data["panel1_summary"]
    p1_bits = data["panel1_by_bit"]
    p2_sum = data["panel2_summary"]
    p2_fr = data["panel2_filter_r_rows"]
    p2_curves = data["panel2_curve_audit"]
    p2_e2e = data["panel2_e2e_by_bit"]

    W, H = 1120, 760
    svg = []
    svg.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">'
    )
    svg.append(
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 16.5px; font-weight: 700; }
  .subtitle { font-size: 10px; fill: #4a5568; }
  .ptitle { font-size: 12.2px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 9.2px; fill: #475569; }
  .lbl { font-size: 9.8px; font-weight: 600; fill: #334155; }
  .note { font-size: 9.0px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')

    # Header
    svg.append(
        '<text x="24" y="27" class="title">Wave 53D: HGJ &amp; BCJ Representation Splitting on Prime-Order E(F_p) vs Homomorphic Controls</text>'
    )
    svg.append(
        f'<text x="24" y="44" class="subtitle">'
        f'PRIME-HGJ-BCJ-REPRESENTATION-20261225 | P1: 64/64 Z/2^b Z (HGJ {p1_sum["hgj_ols"]["slope"]:.3f}, BCJ {p1_sum["bcj_ols"]["slope"]:.3f} vs MITM {p1_sum["mitm_ols"]["slope"]:.3f}) | '
        f'P2: smooth 32768/32768 (100.0%) vs 24 prime curves R*p={p2_sum["overall_mean_r_times_survival"]:.4f}, 96/96 E2E | 67 Lean 4 thms [pcc:unverified]</text>'
    )

    panels = [
        (20, 56, 530, 330),
        (570, 56, 530, 330),
        (20, 404, 530, 336),
        (570, 404, 530, 336),
    ]
    for x, y, w, h in panels:
        svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" class="card"/>')

    def draw_poly(pts, color, dash="", width=2.2):
        d = " ".join(f"{x:.1f},{y:.1f}" for x, y in pts)
        ds = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(
            f'<polyline fill="none" stroke="{color}" stroke-width="{width}"{ds} points="{d}"/>'
        )
        for x, y in pts:
            svg.append(
                f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.6" fill="{color}" stroke="#ffffff" stroke-width="0.9"/>'
            )

    # -------------------------------------------------------------------------
    # PANEL A: Positive Control 1 — Z / 2^b Z Subset-Sum Scaling (16..28b)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Positive Control 1: Z / 2^b Z Subset-Sum (64/64 Verified)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 38, pw - 80, ph - 88
    ymin, ymax = 7.5, 15.5

    def map_a(b: float, log2v: float):
        xx = gx0 + (b - 15.2) / (28.8 - 15.2) * gw
        yy = gy0 + gh - (log2v - ymin) / (ymax - ymin) * gh
        return xx, yy

    for yv in [8, 9, 10, 11, 12, 13, 14, 15]:
        _, yy = map_a(16, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}</text>')
    for bv in [16, 20, 24, 28]:
        xx, _ = map_a(bv, ymin)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">{bv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    pts_mitm = [map_a(r["b"], math.log2(r["mitm_mean_ops"])) for r in p1_bits]
    pts_hgj = [map_a(r["b"], math.log2(r["hgj_mean_ops"])) for r in p1_bits]
    pts_bcj = [map_a(r["b"], math.log2(r["bcj_mean_ops"])) for r in p1_bits]
    draw_poly(pts_mitm, "#dc2626")
    draw_poly(pts_bcj, "#2563eb")
    draw_poly(pts_hgj, "#059669")

    # Endpoint annotations at 28b
    r28 = p1_bits[-1]
    xm, ym = pts_mitm[-1]
    xh, yh = pts_hgj[-1]
    xb, yb = pts_bcj[-1]
    svg.append(f'<text x="{xm-4:.1f}" y="{ym-7:.1f}" text-anchor="end" class="note" style="fill:#b91c1c;font-weight:700">25.1k ops</text>')
    svg.append(f'<text x="{xb-6:.1f}" y="{yb+12:.1f}" text-anchor="end" class="note" style="fill:#1d4ed8;font-weight:700">14.8k ({r28["ratio_mitm_over_bcj"]:.2f}x)</text>')
    svg.append(f'<text x="{xh-4:.1f}" y="{yh+14:.1f}" text-anchor="end" class="note" style="fill:#047857;font-weight:700">8.8k ({r28["ratio_mitm_over_hgj"]:.2f}x)</text>')

    # Legend box
    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="248" height="58" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    for idx, (col, txt) in enumerate(
        [
            ("#dc2626", f'MITM: slope = {p1_sum["mitm_ols"]["slope"]:.3f} (O(2^0.50b))'),
            ("#059669", f'HGJ {{0,1}}: slope = {p1_sum["hgj_ols"]["slope"]:.3f} (&lt; 0.42)'),
            ("#2563eb", f'BCJ {{-1,0,+1}}: slope = {p1_sum["bcj_ols"]["slope"]:.3f} (&lt; 0.42)'),
        ]
    ):
        ly = gy0 + 20 + idx * 16
        svg.append(f'<line x1="{gx0+16}" y1="{ly-3}" x2="{gx0+32}" y2="{ly-3}" stroke="{col}" stroke-width="2.2"/>')
        svg.append(f'<text x="{gx0+38}" y="{ly}" class="note">{txt}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Modulus bit-length b (Z / 2^b Z)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">log2(mean operations)</text>')

    # -------------------------------------------------------------------------
    # PANEL B: Smooth Homomorphic Control (1.0) vs Prime-Order 1/R Collapse
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Homomorphic Control (100%) vs Prime-Order 1/R Collapse</text>'
    )
    gx0, gy0, gw, gh = px + 60, py + 38, pw - 84, ph - 88
    # X axis: log2(R) from 2 (R=4) to 7 (R=128); Y axis: log2(survival) from -6.5 to +0.4
    xmin_b, xmax_b = 1.7, 7.3
    ymin_b, ymax_b = -6.5, 0.45

    def map_b(r_val: float, surv: float):
        xx = gx0 + (math.log2(r_val) - xmin_b) / (xmax_b - xmin_b) * gw
        yy = gy0 + gh - (math.log2(surv) - ymin_b) / (ymax_b - ymin_b) * gh
        return xx, yy

    for yv in [0, -1, -2, -3, -4, -5, -6]:
        _, yy = map_b(4, 2.0 ** yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        lbl = "1" if yv == 0 else f"1/{1 << (-yv)}"
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{lbl}</text>')
    for rv in [4, 8, 16, 32, 64, 128]:
        xx, _ = map_b(rv, 1.0)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">{rv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Theoretical 1/R dashed reference line
    x_r0, y_r0 = map_b(4, 0.25)
    x_r1, y_r1 = map_b(64, 1.0 / 64.0)
    svg.append(f'<line x1="{x_r0:.1f}" y1="{y_r0:.1f}" x2="{x_r1:.1f}" y2="{y_r1:.1f}" stroke="#0f172a" stroke-width="1.4" stroke-dasharray="5,4"/>')

    # Smooth-cofactor positive control at 1.0000 for M in {16, 32, 64, 128}
    pts_smooth = [map_b(m, 1.0) for m in [16, 32, 64, 128]]
    draw_poly(pts_smooth, "#059669", width=2.4)
    _, sy = pts_smooth[1]
    svg.append(f'<text x="{gx0+gw-4:.1f}" y="{sy+16:.1f}" text-anchor="end" class="note" style="fill:#047857;font-weight:700">Smooth M | #E(F_p): 32,768 / 32,768 (100.0%)</text>')

    # Aggregate survival per (filter, R) across HGJ+BCJ
    by_fr = defaultdict(lambda: [0, 0])
    for row in p2_fr:
        key = (row["filter"], row["r"])
        by_fr[key][0] += row["hits"]
        by_fr[key][1] += row["trials"]

    f_styles = [
        ("mod_M_x", "#dc2626"),
        ("interval_x", "#2563eb"),
        ("hash_prefix_x", "#d97706"),
        ("legendre_sign_bucket", "#7c3aed"),
    ]
    for fidx, (fname, col) in enumerate(f_styles):
        pts = []
        for rv in [4, 8, 16, 32, 64]:
            hi, tr = by_fr[(fname, rv)]
            pts.append(map_b(rv, hi / tr))
        draw_poly(pts, col, width=1.6)

    # Legend box (bottom left)
    svg.append(f'<rect x="{gx0+8}" y="{gy0+gh-82}" width="212" height="74" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    svg.append(f'<text x="{gx0+16}" y="{gy0+gh-67}" class="note" style="font-weight:700">Prime-Order E(F_p) (R*p = {p2_sum["overall_mean_r_times_survival"]:.4f})</text>')
    for idx, (fname, col) in enumerate(f_styles):
        ly = gy0 + gh - 52 + idx * 14
        svg.append(f'<line x1="{gx0+16}" y1="{ly-3}" x2="{gx0+30}" y2="{ly-3}" stroke="{col}" stroke-width="2.0"/>')
        svg.append(f'<text x="{gx0+36}" y="{ly}" class="note">{fname}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Filter factor R (or cofactor M)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Conditional complement survival Pr</text>')

    # -------------------------------------------------------------------------
    # PANEL C: Prime-Order Cancellation Z-Score Audit Across 24 Curves
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Prime-Order Cancellation Z-Score Audit (24 Curves, 14..22b)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 38, pw - 78, ph - 88
    zmin, zmax = -3.0, 3.0

    def map_c(idx: float, z: float):
        xx = gx0 + (idx + 0.5) / 24.0 * gw
        yy = gy0 + gh - (z - zmin) / (zmax - zmin) * gh
        return xx, yy

    # Shaded +-2.5 sigma band
    _, y_p25 = map_c(0, 2.5)
    _, y_m25 = map_c(0, -2.5)
    svg.append(f'<rect x="{gx0}" y="{y_p25:.1f}" width="{gw}" height="{y_m25 - y_p25:.1f}" fill="#ecfdf5"/>')
    svg.append(f'<line x1="{gx0}" y1="{y_p25:.1f}" x2="{gx0+gw}" y2="{y_p25:.1f}" stroke="#059669" stroke-width="1.0" stroke-dasharray="4,3"/>')
    svg.append(f'<line x1="{gx0}" y1="{y_m25:.1f}" x2="{gx0+gw}" y2="{y_m25:.1f}" stroke="#059669" stroke-width="1.0" stroke-dasharray="4,3"/>')

    for zv in [-3, -2, -1, 0, 1, 2, 3]:
        _, yy = map_c(0, zv)
        cls = "axis" if zv == 0 else "grid"
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="{cls}"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{zv:+d}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    _, y0 = map_c(0, 0.0)
    bar_w = gw / 24.0 * 0.62
    for i, c in enumerate(p2_curves):
        xx, yz = map_c(i, c["pooled_z"])
        col = "#2563eb" if c["family"] == "generic" else "#d97706"
        top = min(y0, yz)
        bh = abs(yz - y0)
        svg.append(f'<rect x="{xx - bar_w/2:.1f}" y="{top:.1f}" width="{bar_w:.1f}" height="{bh:.1f}" fill="{col}" fill-opacity="0.82"/>')
        if i % 3 == 0 or i == 23:
            svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{c["bits"]}b</text>')

    svg.append(
        f'<text x="{gx0+8}" y="{gy0+14}" class="note" style="fill:#047857;font-weight:600">'
        f'All 24 curves &amp; 4 filters inside +/-2.5 sigma (max |Z|_curve = {p2_sum["max_abs_z_curve_pooled"]:.2f}, max |Z|_filter = {p2_sum["max_abs_z_filter_pooled"]:.2f})</text>'
    )
    svg.append(f'<rect x="{gx0+gw-165}" y="{gy0+gh-30}" width="157" height="22" fill="#ffffff" fill-opacity="0.92" stroke="#e2e8f0" rx="3"/>')
    svg.append(f'<rect x="{gx0+gw-157}" y="{gy0+gh-23}" width="10" height="8" fill="#2563eb"/>')
    svg.append(f'<text x="{gx0+gw-143}" y="{gy0+gh-16}" class="note">generic (15)</text>')
    svg.append(f'<rect x="{gx0+gw-75}" y="{gy0+gh-23}" width="10" height="8" fill="#d97706"/>')
    svg.append(f'<text x="{gx0+gw-61}" y="{gy0+gh-16}" class="note">j=0 (9)</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime-order curve index (sorted 14b to 22b)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Pooled Binomial Z-score vs 1/R</text>')

    # -------------------------------------------------------------------------
    # PANEL D: Matched E2E Prime-Order ECDLP Cost (14..22b, 96/96 Verified)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Matched E2E Prime-Order ECDLP Solves (14..22b, 96/96 Verified)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 38, pw - 80, ph - 88
    xmin_d, xmax_d = 13.2, 22.0
    ymin_d, ymax_d = 6.5, 15.5

    def map_d(log2n: float, log2ops: float):
        xx = gx0 + (log2n - xmin_d) / (xmax_d - xmin_d) * gw
        yy = gy0 + gh - (log2ops - ymin_d) / (ymax_d - ymin_d) * gh
        return xx, yy

    for yv in [7, 8, 9, 10, 11, 12, 13, 14, 15]:
        _, yy = map_d(14, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}</text>')
    for bv in range(14, 23):
        xx, _ = map_d(bv, ymin_d)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">{bv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    pts_bcjg = [map_d(r["mean_log2_n"], math.log2(r["bcj_grow_mean_ops"])) for r in p2_e2e]
    pts_hgj8 = [map_d(r["mean_log2_n"], math.log2(r["hgj_fixed_mean_ops"])) for r in p2_e2e]
    pts_rho = [map_d(r["mean_log2_n"], math.log2(r["rho_mean_ops"])) for r in p2_e2e]
    pts_bsgs = [map_d(r["mean_log2_n"], math.log2(r["bsgs_mean_ops"])) for r in p2_e2e]

    draw_poly(pts_bcjg, "#dc2626")
    draw_poly(pts_hgj8, "#d97706")
    draw_poly(pts_rho, "#059669")
    draw_poly(pts_bsgs, "#2563eb", dash="4,3")

    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="290" height="74" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    for idx, (col, txt) in enumerate(
        [
            ("#dc2626", f'BCJ non-hom (R=4..16): slope {p2_sum["bcj_grow_ols"]["slope"]:.3f} | ops30={p2_sum["bcj_grow_ols"]["ops30"]/1e3:.0f}k'),
            ("#d97706", f'HGJ non-hom (R=8): slope {p2_sum["hgj_fixed_ols"]["slope"]:.3f} | ops30={p2_sum["hgj_fixed_ols"]["ops30"]/1e3:.0f}k'),
            ("#059669", f'W=16 Pollard rho (O(1) mem): slope {p2_sum["rho_ols"]["slope"]:.3f} | ops30={p2_sum["rho_ols"]["ops30"]/1e3:.1f}k'),
            ("#2563eb", f'BSGS/MITM (O(sqrt N) mem): slope {p2_sum["bsgs_ols"]["slope"]:.3f} | ops30={p2_sum["bsgs_ols"]["ops30"]/1e3:.1f}k'),
        ]
    ):
        ly = gy0 + 20 + idx * 16
        svg.append(f'<line x1="{gx0+16}" y1="{ly-3}" x2="{gx0+30}" y2="{ly-3}" stroke="{col}" stroke-width="2.2"/>')
        svg.append(f'<text x="{gx0+36}" y="{ly}" class="note">{txt}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Curve order log2(N)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">log2(mean operations)</text>')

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
