#!/usr/bin/env python3
"""Generate publication-grade 4-panel vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-cayley-cheeger-astar-metric-ec/results.json.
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
            / "20261225-prime-cayley-cheeger-astar-metric-ec"
            / "results.json"
        ).read_text()
    )

    p1 = data["panel1_summary"]
    p1_rows = data["panel1_rows"]
    p2 = data["panel2_summary"]
    p2_rows = data["panel2_rows"]
    p3a = data["panel3a_summary"]
    p3a_rows = data["panel3a_rows"]
    p3b = data["panel3b_summary"]
    p4 = data["panel4_summary"]
    p4_bits = data["panel4_by_bits"]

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
  .ptitle { font-size: 11.8px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 9.2px; fill: #475569; }
  .lbl { font-size: 9.6px; font-weight: 600; fill: #334155; }
  .note { font-size: 8.8px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')

    svg.append(
        '<text x="24" y="27" class="title">Wave 97A: Cayley-Graph Cheeger Conductance, A* Search &amp; ALT Metric Distortion vs Prime-Order E(F_p)</text>'
    )
    svg.append(
        f'<text x="24" y="44" class="subtitle">PRIME-CAYLEY-GRAPH-CHEEGER-MINCUT-ASTAR-METRIC-EC-WALL-20261225 | 16 tori, 16 Cayley 8..14b, 16 spectral 8..11b, 28 cold 12..18b (28k pairs), 143 Lean 4 thms | Wall {data["wall_s"]:.2f}s [pcc:unverified]</text>'
    )

    panels = [
        (20, 56, 540, 346),
        (580, 56, 540, 346),
        (20, 418, 540, 346),
        (580, 418, 540, 346),
    ]
    for px, py, pw, ph in panels:
        svg.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" class="card"/>')

    def poly(pts, color, dash="", width=2.1, r=3.0):
        d = " ".join(f"{x:.1f},{y:.1f}" for x, y in pts)
        ds = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(
            f'<polyline fill="none" stroke="{color}" stroke-width="{width}"{ds} points="{d}"/>'
        )
        for x, y in pts:
            svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{r}" fill="{color}"/>')

    # ------------------------------------------------------------------
    # Panel A (Top-Left): 2D Torus A* Control & Cayley Panel 2 Traversal Paradox
    # ------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+16}" y="{py+22}" class="ptitle">A. Positive Controls: 2D Torus A* (262x) &amp; Cayley Bidir-BFS Paradox</text>'
    )
    gx0, gy0, gw, gh = px + 60, py + 42, pw - 84, ph - 92
    xmin, xmax = 7.5, 16.5
    ymin, ymax = 2.0, 16.0
    for yv in [2, 4, 6, 8, 10, 12, 14, 16]:
        yy = gy0 + gh - ((yv - ymin) / (ymax - ymin)) * gh
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}</text>')
    for xv in [8, 10, 12, 14, 16]:
        xx = gx0 + ((xv - xmin) / (xmax - xmin)) * gw
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    def map_a(lx, ly):
        return (
            gx0 + ((lx - xmin) / (xmax - xmin)) * gw,
            gy0 + gh - ((ly - ymin) / (ymax - ymin)) * gh,
        )

    pts_tbfs = [map_a(math.log2(r["n"]), math.log2(r["mean_bfs_exp"])) for r in p1_rows]
    pts_tast = [map_a(math.log2(r["n"]), math.log2(r["mean_astar_exp"])) for r in p1_rows]
    p2_sorted = sorted(p2_rows, key=lambda r: r["order"])
    pts_cuni = [map_a(math.log2(r["order"]), math.log2(r["mean_unidir_nodes"])) for r in p2_sorted]
    pts_cshr = [map_a(math.log2(r["order"]), math.log2(r["mean_shared_bidir_nodes"])) for r in p2_sorted]
    pts_cbi = [map_a(math.log2(r["order"]), math.log2(r["mean_bidir_nodes"])) for r in p2_sorted]

    poly(pts_tbfs, "#94a3b8", dash="5,3", width=1.8, r=2.3)
    poly(pts_cuni, "#dc2626", width=2.0, r=2.5)
    poly(pts_cshr, "#ea580c", dash="4,2", width=1.9, r=2.4)
    poly(pts_cbi, "#2563eb", width=2.1, r=2.6)
    poly(pts_tast, "#059669", width=2.2, r=2.6)

    svg.append(
        f'<rect x="{gx0+8}" y="{gy0+6}" width="268" height="86" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>'
    )
    leg_a = [
        ("#dc2626", "", f'Cayley unidir BFS (slope {p2["ols_slope_unidir_nodes"]:.2f}, diam<=6)'),
        ("#94a3b8", "5,3", f'2D torus unidir BFS (slope {p1["ols_slope_bfs_expansions"]:.2f})'),
        ("#ea580c", "4,2", f'Cayley shared-ball bidir (slope {p2["ols_slope_shared_bidir_nodes"]:.2f})'),
        ("#2563eb", "", f'Cayley split-basis MITM (slope {p2["ols_slope_bidir_nodes"]:.2f}, 64/64)'),
        ("#059669", "", f'2D torus exact A* (slope {p1["ols_slope_astar_expansions"]:.2f}, {p1["speedup_at_65536"]:.0f}x)'),
    ]
    for idx, (col, dsh, txt) in enumerate(leg_a):
        ly = gy0 + 19 + idx * 15
        ds = f' stroke-dasharray="{dsh}"' if dsh else ""
        svg.append(f'<line x1="{gx0+14}" y1="{ly}" x2="{gx0+32}" y2="{ly}" stroke="{col}" stroke-width="2.0"{ds}/>')
        svg.append(f'<text x="{gx0+38}" y="{ly+3}" class="note">{esc(txt)}</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Graph size log2(N)</text>')
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Visited nodes log2(V)</text>'
    )

    # ------------------------------------------------------------------
    # Panel B (Top-Right): Cheeger Conductance (2D Torus 1/m vs Cayley Expander)
    # ------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+16}" y="{py+22}" class="ptitle">B. Cheeger Conductance: 2D Torus 1/sqrt(N) Wall vs Cay(E(F_p), S)</text>'
    )
    gx0, gy0, gw, gh = px + 60, py + 42, pw - 84, ph - 92
    xmin_b, xmax_b = 7.0, 16.5
    ymin_b, ymax_b = -8.5, -1.0
    for yv in [-8, -7, -6, -5, -4, -3, -2, -1]:
        yy = gy0 + gh - ((yv - ymin_b) / (ymax_b - ymin_b)) * gh
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}</text>')
    for xv in [8, 10, 12, 14, 16]:
        xx = gx0 + ((xv - xmin_b) / (xmax_b - xmin_b)) * gw
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    def map_b(lx, ly):
        return (
            gx0 + ((lx - xmin_b) / (xmax_b - xmin_b)) * gw,
            gy0 + gh - ((ly - ymin_b) / (ymax_b - ymin_b)) * gh,
        )

    pts_tphi = [map_b(math.log2(r["n"]), math.log2(r["phi_sweep"])) for r in p1_rows]
    p3a_sorted = sorted(p3a_rows, key=lambda r: r["order"])
    pts_cpow2 = [map_b(math.log2(r["order"]), math.log2(r["pow2_phi_sweep"])) for r in p3a_sorted]
    pts_crand = [map_b(math.log2(r["order"]), math.log2(r["rand_phi_sweep"])) for r in p3a_sorted]
    pts_clb = [map_b(math.log2(r["order"]), math.log2(r["pow2_phi_lb"])) for r in p3a_sorted]

    poly(pts_crand, "#7c3aed", width=2.0, r=2.6)
    poly(pts_cpow2, "#059669", width=2.2, r=2.8)
    poly(pts_clb, "#2563eb", dash="4,2", width=1.8, r=2.2)
    poly(pts_tphi, "#dc2626", width=2.3, r=2.8)

    svg.append(
        f'<rect x="{gx0+168}" y="{gy0+6}" width="276" height="76" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>'
    )
    leg_b = [
        ("#7c3aed", "", f'Cayley S_rand sweep (mean {p3a["rand_mean_phi_sweep"]:.3f}, min {p3a["rand_min_phi_sweep"]:.3f})'),
        ("#059669", "", f'Cayley S_pow2 sweep (mean {p3a["pow2_mean_phi_sweep"]:.3f}, h>=4.0)'),
        ("#2563eb", "4,2", f'Cayley S_pow2 Cheeger LB (min {p3a["pow2_min_phi_lb"]:.3f})'),
        ("#dc2626", "", f'2D torus sweep Phi=1/m (OLS {p1["ols_slope_torus_phi_sweep"]:.3f} -> 0)'),
    ]
    for idx, (col, dsh, txt) in enumerate(leg_b):
        ly = gy0 + 19 + idx * 16
        ds = f' stroke-dasharray="{dsh}"' if dsh else ""
        svg.append(f'<line x1="{gx0+174}" y1="{ly}" x2="{gx0+192}" y2="{ly}" stroke="{col}" stroke-width="2.0"{ds}/>')
        svg.append(f'<text x="{gx0+198}" y="{ly+3}" class="note">{esc(txt)}</text>')
    svg.append(
        f'<text x="{gx0+gw-8}" y="{gy0+gh-10}" text-anchor="end" class="note" style="fill:#b91c1c;font-weight:700">Torus m=256: Phi=0.0039 (56x below EC Cayley)</text>'
    )
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Graph size log2(N)</text>')
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Conductance log2(Phi)</text>'
    )

    # ------------------------------------------------------------------
    # Panel C (Bottom-Left): Metric Distortion & 4-Heuristic AUC / |r| Collapse
    # ------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+16}" y="{py+22}" class="ptitle">C. Metric Distortion Wall: 28,000 Cold E(F_p) Pairs vs Torus Control</text>'
    )
    gx0, gy0, gw, gh = px + 60, py + 44, pw - 84, ph - 102
    for yv in [0.0, 0.25, 0.50, 0.75, 1.0]:
        yy = gy0 + gh - yv * gh
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv:.2f}</text>')
    y_half = gy0 + gh - 0.5 * gh
    svg.append(
        f'<line x1="{gx0}" y1="{y_half:.1f}" x2="{gx0+gw}" y2="{y_half:.1f}" stroke="#64748b" stroke-width="1.2" stroke-dasharray="4,3"/>'
    )
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    bars = [
        ("Torus d_1", p1["torus_metric_auc"], abs(p1["torus_metric_pearson_r"]), "#059669"),
        ("|xP-xQ|", p3b["pooled_auc_dx"], abs(p3b["pooled_r_dx"]), "#dc2626"),
        ("pop(x^x)", p3b["pooled_auc_hamming"], abs(p3b["pooled_r_hamming"]), "#ea580c"),
        ("|yP-yQ|", p3b["pooled_auc_dy"], abs(p3b["pooled_r_dy"]), "#d97706"),
        ("ALT-16", p3b["pooled_auc_alt16"], abs(p3b["pooled_r_alt16"]), "#7c3aed"),
    ]
    bw = 30
    group_w = gw / len(bars)
    for idx, (label, auc_v, r_v, col) in enumerate(bars):
        cx = gx0 + (idx + 0.5) * group_w
        # Left bar: AUC
        ah = auc_v * gh
        svg.append(
            f'<rect x="{cx - bw - 2:.1f}" y="{gy0 + gh - ah:.1f}" width="{bw}" height="{ah:.1f}" fill="{col}" fill-opacity="0.85" rx="2"/>'
        )
        svg.append(
            f'<text x="{cx - bw/2 - 2:.1f}" y="{gy0 + gh - ah - 4:.1f}" text-anchor="middle" class="note">{auc_v:.3f}</text>'
        )
        # Right bar: |r|
        rh = max(r_v * gh, 2.0)
        svg.append(
            f'<rect x="{cx + 2:.1f}" y="{gy0 + gh - rh:.1f}" width="{bw}" height="{rh:.1f}" fill="#1e293b" fill-opacity="0.78" rx="2"/>'
        )
        svg.append(
            f'<text x="{cx + bw/2 + 2:.1f}" y="{gy0 + gh - rh - 4:.1f}" text-anchor="middle" class="note">{r_v:.4f}</text>'
        )
        svg.append(
            f'<text x="{cx:.1f}" y="{gy0 + gh + 16}" text-anchor="middle" class="tick">{esc(label)}</text>'
        )

    svg.append(
        f'<text x="{gx0+gw-6}" y="{gy0+16}" text-anchor="end" class="note">Colored = ROC AUC (0.50 null) | Dark = |Pearson r|</text>'
    )
    svg.append(
        f'<text x="{gx0+gw-6}" y="{gy0+31}" text-anchor="end" class="note" style="fill:#b91c1c;font-weight:700">Cold max|r|={p3b["max_pooled_abs_r"]:.4f}, max MI={p3b["max_pooled_mi_bc_bits"]:.5f}b, dist={p3b["mean_distortion_ratio_dx"]:.0f}x</text>'
    )
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Heuristic candidate (left: 2D torus positive control; right: 4 cold EC probes)</text>')
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">ROC AUC / |Pearson r|</text>'
    )

    # ------------------------------------------------------------------
    # Panel D (Bottom-Right): Live 12b..18b Cold E2E Scaling (A*/ALT vs W=16 Rho)
    # ------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+16}" y="{py+22}" class="ptitle">D. Live 12b..18b Cold EC Benchmarks: A*/ALT (0/28) vs W=16 Pollard Rho</text>'
    )
    gx0, gy0, gw, gh = px + 60, py + 42, pw - 84, ph - 92
    xmin_d, xmax_d = 11.7, 18.3
    ymin_d, ymax_d = 5.5, 17.5
    for yv in [6, 8, 10, 12, 14, 16]:
        yy = gy0 + gh - ((yv - ymin_d) / (ymax_d - ymin_d)) * gh
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}</text>')
    for xv in [12, 13, 14, 15, 16, 17, 18]:
        xx = gx0 + ((xv - xmin_d) / (xmax_d - xmin_d)) * gw
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    def map_d(b, ly):
        return (
            gx0 + ((b - xmin_d) / (xmax_d - xmin_d)) * gw,
            gy0 + gh - ((ly - ymin_d) / (ymax_d - ymin_d)) * gh,
        )

    pts_ac = [map_d(r["bits"], math.log2(r["astar_coord_mean_ops"])) for r in p4_bits]
    pts_al = [map_d(r["bits"], math.log2(r["alt16_mean_ops"])) for r in p4_bits]
    pts_rh = [map_d(r["bits"], math.log2(r["rho_mean_ops"])) for r in p4_bits]

    poly(pts_ac, "#dc2626", width=2.2, r=3.0)
    poly(pts_al, "#7c3aed", dash="5,3", width=2.0, r=2.7)
    poly(pts_rh, "#059669", width=2.4, r=3.2)

    x18c, y18c = pts_ac[-1]
    ratio_18 = p4_bits[-1]["astar_coord_mean_ops"] / p4_bits[-1]["rho_mean_ops"]
    svg.append(
        f'<text x="{x18c-6:.1f}" y="{y18c+14:.1f}" text-anchor="end" class="note" style="fill:#b91c1c;font-weight:700">0/28 sub-rho ({ratio_18:.1f}x rho at 18b, capped!)</text>'
    )
    x18r, y18r = pts_rh[-1]
    svg.append(
        f'<text x="{x18r-6:.1f}" y="{y18r-8:.1f}" text-anchor="end" class="note" style="fill:#047857;font-weight:700">112/112 rho, 720 B RAM (slope {p4["rho_ols_slope_ops"]:.3f})</text>'
    )

    svg.append(
        f'<rect x="{gx0+8}" y="{gy0+6}" width="318" height="72" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>'
    )
    leg_d = [
        ("#dc2626", "", "Cold A* coord probe (capped 4*sqrt(N) pops, 0/28 solves)"),
        ("#7c3aed", "5,3", "Cold ALT-16 landmark probe (capped 4*sqrt(N) pops, 0/28)"),
        ("#059669", "", f'W=16 negation Pollard rho (112/112, O(1) 720 B RAM)'),
        ("#475569", "", "secp256k1: diam<=256, bidir>=2^128 RAM vs rho O(1) RAM"),
    ]
    for idx, (col, dsh, txt) in enumerate(leg_d):
        ly = gy0 + 19 + idx * 16
        ds = f' stroke-dasharray="{dsh}"' if dsh else ""
        if idx < 3:
            svg.append(f'<line x1="{gx0+14}" y1="{ly}" x2="{gx0+32}" y2="{ly}" stroke="{col}" stroke-width="2.0"{ds}/>')
        svg.append(f'<text x="{gx0+38}" y="{ly+3}" class="note">{esc(txt)}</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Cold prime-order curve bit-length n</text>')
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Work cost log2(EC group ops)</text>'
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
