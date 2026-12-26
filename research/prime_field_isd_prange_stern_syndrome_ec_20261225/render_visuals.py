#!/usr/bin/env python3
"""Generate publication-grade 4-panel vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-isd-prange-stern-syndrome-ec/results.json.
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
            / "20261225-prime-isd-prange-stern-syndrome-ec"
            / "results.json"
        ).read_text()
    )

    p1_cells = data["panel1_cells"]
    p2_sum = data["panel2_summary"]
    p2_bits = data["panel2_by_bit"]
    p3_sum = data["panel3_summary"]
    p3_bits = data["panel3_by_bit"]
    p4_sum = data["panel4_summary"]
    p4_bits = data["panel4_by_bit"]

    W, H = 1120, 760
    svg = []
    svg.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">'
    )
    svg.append(
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 16px; font-weight: 700; }
  .subtitle { font-size: 9.8px; fill: #4a5568; }
  .ptitle { font-size: 12px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 9.0px; fill: #475569; }
  .lbl { font-size: 9.6px; font-weight: 600; fill: #334155; }
  .note { font-size: 8.8px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')

    c42_w6 = [c for c in p1_cells if c["n"] == 42 and c["w"] == 6][0]
    svg.append(
        '<text x="24" y="27" class="title">Wave 94A: Prange &amp; Stern ISD Binary-Syndrome Decoding vs Prime-Order E(F_p)</text>'
    )
    svg.append(
        f'<text x="24" y="44" class="subtitle">'
        f'PRIME-ISD-PRANGE-STERN-SYNDROME-EC-WALL-20261225 | P1 F_2 ISD: 48/48 ({c42_w6["speedup_stern_vs_exhaustive"]:.0f}x at n=42,w=6) | '
        f'P2 w=4 EC: 96/96 (OLS {p2_sum["stern_ols"]["slope"]:.3f}) | P3/4 Cold: 0/28 Gauss, wt/m={p3_sum["overall_mean_wt_ratio"]:.4f}, AUC={p3_sum["auc_x_vs_high_wt"]:.4f}, 157 Lean 4 thms [pcc:unverified]</text>'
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
                f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.4" fill="{color}" stroke="#ffffff" stroke-width="0.9"/>'
            )

    # -------------------------------------------------------------------------
    # PANEL A: Positive Control A — F_2 Prange & Stern ISD vs Exhaustive C(n, 6)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Positive Control A: F_2 Linear-Code ISD (w=6, 48/48 Verified)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 38, pw - 80, ph - 88
    ymin_a, ymax_a = 5.0, 23.5

    def map_a(n_val: float, log2v: float):
        xx = gx0 + (n_val - 22.5) / (43.5 - 22.5) * gw
        yy = gy0 + gh - (log2v - ymin_a) / (ymax_a - ymin_a) * gh
        return xx, yy

    for yv in [6, 9, 12, 15, 18, 21]:
        _, yy = map_a(24, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}</text>')
    for nv in [24, 30, 36, 42]:
        xx, _ = map_a(nv, ymin_a)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">[{nv},{nv//2}]</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    w6_rows = [c for c in p1_cells if c["w"] == 6]
    pts_ex = [map_a(c["n"], math.log2(c["exhaustive_space"])) for c in w6_rows]
    pts_pr = [map_a(c["n"], math.log2(c["prange_mean_ops"])) for c in w6_rows]
    pts_st = [map_a(c["n"], math.log2(c["stern_mean_ops"])) for c in w6_rows]
    draw_poly(pts_ex, "#dc2626", dash="4,3")
    draw_poly(pts_pr, "#d97706")
    draw_poly(pts_st, "#059669")

    xe, ye = pts_ex[-1]
    xp, yp = pts_pr[-1]
    xs, ys = pts_st[-1]
    svg.append(f'<text x="{xe-4:.1f}" y="{ye-6:.1f}" text-anchor="end" class="note" style="fill:#b91c1c;font-weight:700">C(42,6)=5.25M</text>')
    svg.append(f'<text x="{xp-4:.1f}" y="{yp-7:.1f}" text-anchor="end" class="note" style="fill:#b45309;font-weight:700">12.6k ({c42_w6["speedup_prange_vs_exhaustive"]:.0f}x)</text>')
    svg.append(f'<text x="{xs-4:.1f}" y="{ys+13:.1f}" text-anchor="end" class="note" style="fill:#047857;font-weight:700">701 ops ({c42_w6["speedup_stern_vs_exhaustive"]:.0f}x)</text>')

    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="246" height="58" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    for idx, (col, txt) in enumerate(
        [
            ("#dc2626", "Exhaustive search space C(n, 6)"),
            ("#d97706", "Prange ISD (F_2 Gauss H_{I^c}^{-1} s)"),
            ("#059669", f'Stern (k+l) ISD: {c42_w6["speedup_stern_vs_prange_ops"]:.1f}x vs Prange at n=42'),
        ]
    ):
        ly = gy0 + 20 + idx * 16
        svg.append(f'<line x1="{gx0+16}" y1="{ly-3}" x2="{gx0+32}" y2="{ly-3}" stroke="{col}" stroke-width="2.2"/>')
        svg.append(f'<text x="{gx0+38}" y="{ly}" class="note">{txt}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Random binary linear code [n, n/2] (w = 6)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">log2(mean operations)</text>')

    # -------------------------------------------------------------------------
    # PANEL B: Positive Control B — Low-Weight w=4 EC Stern Split-MITM (14..26b)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Positive Control B: w=4 E(F_p) Stern Split-MITM (96/96 Verified)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 38, pw - 80, ph - 88
    xmin_b, xmax_b = 13.0, 26.5
    ymin_b, ymax_b = 6.0, 15.0

    def map_b(log2n: float, log2ops: float):
        xx = gx0 + (log2n - xmin_b) / (xmax_b - xmin_b) * gw
        yy = gy0 + gh - (log2ops - ymin_b) / (ymax_b - ymin_b) * gh
        return xx, yy

    for yv in [6, 8, 10, 12, 14]:
        _, yy = map_b(14, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}</text>')
    for bv in [14, 16, 18, 20, 22, 24, 26]:
        xx, _ = map_b(bv, ymin_b)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">{bv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    pts_p2_rho = [map_b(r["mean_log2_n"], math.log2(r["rho_mean_ops"])) for r in p2_bits]
    pts_p2_st = [map_b(r["mean_log2_n"], math.log2(r["stern_mean_ops"])) for r in p2_bits]
    draw_poly(pts_p2_rho, "#dc2626")
    draw_poly(pts_p2_st, "#059669")

    xr, yr = pts_p2_rho[-1]
    xs, ys = pts_p2_st[-1]
    svg.append(f'<text x="{xr-4:.1f}" y="{yr-7:.1f}" text-anchor="end" class="note" style="fill:#b91c1c;font-weight:700">16.4k ops (26b)</text>')
    svg.append(f'<text x="{xs-4:.1f}" y="{ys+14:.1f}" text-anchor="end" class="note" style="fill:#047857;font-weight:700">436 ops ({p2_sum["speedup_at_26b_ops"]:.1f}x faster)</text>')

    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="286" height="44" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    for idx, (col, txt) in enumerate(
        [
            ("#dc2626", f'W=16 Pollard rho: slope {p2_sum["rho_ols"]["slope"]:.3f} | ops30={p2_sum["rho_ols"]["ops30"]/1e3:.1f}k'),
            ("#059669", f'w=4 Stern split-MITM: slope {p2_sum["stern_ols"]["slope"]:.3f} (&lt;&lt; 0.50) | ops30={p2_sum["stern_ols"]["ops30"]:.0f}'),
        ]
    ):
        ly = gy0 + 20 + idx * 16
        svg.append(f'<line x1="{gx0+16}" y1="{ly-3}" x2="{gx0+32}" y2="{ly-3}" stroke="{col}" stroke-width="2.2"/>')
        svg.append(f'<text x="{gx0+38}" y="{ly}" class="note">{txt}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime-order curve log2(N) (14b..26b, 24 curves)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">log2(mean EC operations)</text>')

    # -------------------------------------------------------------------------
    # PANEL C: Cold E(F_p) Weight Concentration & Exact Weight-Oracle Scaling
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Cold Keys (28,000): Weight Concentration &amp; Oracle Wall (12..18b)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 38, pw - 80, ph - 88
    xmin_c, xmax_c = 11.5, 18.5
    ymin_c, ymax_c = 3.0, 11.0

    def map_c(log2n: float, log2v: float):
        xx = gx0 + (log2n - xmin_c) / (xmax_c - xmin_c) * gw
        yy = gy0 + gh - (log2v - ymin_c) / (ymax_c - ymin_c) * gh
        return xx, yy

    for yv in [4, 5, 6, 7, 8, 9, 10]:
        _, yy = map_c(12, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}</text>')
    for bv in range(12, 19):
        xx, _ = map_c(bv, ymin_c)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">{bv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    pts_full = [map_c(r["mean_log2_n"], math.log2(r["mean_oracle_full_ops_est"])) for r in p3_bits]
    pts_tab = [map_c(r["mean_log2_n"], math.log2(r["mean_oracle_table_size"])) for r in p3_bits]
    draw_poly(pts_full, "#dc2626")
    draw_poly(pts_tab, "#2563eb")

    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="318" height="72" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    for idx, (col, txt) in enumerate(
        [
            ("#dc2626", f'Full rand-partition Stern (w-oracle): slope {p3_sum["oracle_full_ops_est_ols"]["slope"]:.3f} (Theta(sqrt N))'),
            ("#2563eb", f'Single-partition table C(m/2,w/2): slope {p3_sum["oracle_table_ols"]["slope"]:.3f} (exp RAM)'),
        ]
    ):
        ly = gy0 + 20 + idx * 16
        svg.append(f'<line x1="{gx0+16}" y1="{ly-3}" x2="{gx0+30}" y2="{ly-3}" stroke="{col}" stroke-width="2.2"/>')
        svg.append(f'<text x="{gx0+36}" y="{ly}" class="note">{txt}</text>')
    svg.append(
        f'<text x="{gx0+16}" y="{gy0+54}" class="note" style="fill:#0f172a">Cold wt(k)/m = {p3_sum["overall_mean_wt_ratio"]:.4f} | AUC = {p3_sum["auc_x_vs_high_wt"]:.4f} | MI_bc = {p3_sum["mi_bc_bits"]:.5f} b</text>'
    )
    svg.append(
        f'<text x="{gx0+16}" y="{gy0+69}" class="note" style="fill:#b91c1c;font-weight:700">secp256k1: C(128,64)=2^{p3_sum["secp256k1"]["log2_c_128_64"]:.2f} RAM; total ops=2^{p3_sum["secp256k1"]["log2_total_stern_ops_w128"]:.2f}</text>'
    )

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Cold curve order log2(N) (28 curves, 28,000 keys)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">log2(table size / ops)</text>')

    # -------------------------------------------------------------------------
    # PANEL D: Panel 4 Live E2E Cold Benchmarks (Ops & RAM, 12..18b)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Live Cold E2E Benchmarks: Pollard rho vs Weight-Oracle Stern</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 38, pw - 80, ph - 88
    xmin_d, xmax_d = 11.5, 18.5
    ymin_d, ymax_d = 3.5, 11.5

    def map_d(log2n: float, log2v: float):
        xx = gx0 + (log2n - xmin_d) / (xmax_d - xmin_d) * gw
        yy = gy0 + gh - (log2v - ymin_d) / (ymax_d - ymin_d) * gh
        return xx, yy

    for yv in [4, 5, 6, 7, 8, 9, 10, 11]:
        _, yy = map_d(12, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}</text>')
    for bv in range(12, 19):
        xx, _ = map_d(bv, ymin_d)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">{bv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    pts_p4_wo_ops = [map_d(r["mean_log2_n"], math.log2(r["stern_oracle_mean_ops"])) for r in p4_bits]
    pts_p4_rho_ops = [map_d(r["mean_log2_n"], math.log2(r["rho_mean_ops"])) for r in p4_bits]
    pts_p4_wo_ram = [map_d(r["mean_log2_n"], math.log2(r["stern_oracle_mean_ram"])) for r in p4_bits]
    pts_p4_rho_ram = [map_d(r["mean_log2_n"], math.log2(r["rho_mean_ram"])) for r in p4_bits]

    draw_poly(pts_p4_wo_ops, "#dc2626")
    draw_poly(pts_p4_rho_ops, "#059669")
    draw_poly(pts_p4_wo_ram, "#2563eb", dash="4,3")
    draw_poly(pts_p4_rho_ram, "#7c3aed", dash="2,2")

    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="318" height="84" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    for idx, (col, txt) in enumerate(
        [
            ("#dc2626", f'Cold weight-oracle Stern ops (28/28): slope {p4_sum["stern_oracle_ops_ols"]["slope"]:.3f} | ops30={p4_sum["stern_oracle_ops_ols"]["ops30"]/1e3:.1f}k'),
            ("#059669", f'W=16 Pollard rho ops (112/112, 0 rst): slope {p4_sum["rho_ols"]["slope"]:.3f} | ops30={p4_sum["rho_ols"]["ops30"]/1e3:.1f}k'),
            ("#2563eb", f'Cold weight-oracle Stern RAM: slope {p4_sum["stern_oracle_ram_ols"]["slope"]:.3f} (exp table)'),
            ("#7c3aed", "Pollard rho RAM: constant 20 entries (O(1)) | F_p Gauss: 0/28 solves"),
        ]
    ):
        ly = gy0 + 20 + idx * 16
        svg.append(f'<line x1="{gx0+16}" y1="{ly-3}" x2="{gx0+30}" y2="{ly-3}" stroke="{col}" stroke-width="2.2"/>')
        svg.append(f'<text x="{gx0+36}" y="{ly}" class="note">{txt}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Cold curve order log2(N) (12b..18b, 28 curves)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">log2(ops or peak RAM entries)</text>')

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
